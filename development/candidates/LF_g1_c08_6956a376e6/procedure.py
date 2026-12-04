import math
import statistics

def research(g, api):
    parent = api.parent()
    diag = None
    if g["diag_n"] > 0:
        diag = api.diagnose(parent, "diag", g["diag_n"])
    n_t = int(round(g["n_prop"] * g["frac_targeted"])) if diag else 0
    props = api.targeted(diag["id"])[:n_t] if n_t else []
    tries = 0
    while len(props) < g["n_prop"] and tries < 20 * g["n_prop"]:
        tries += 1
        c = api.jitter(parent, g["sigma"], genes=True, p_gene=g["p_gene"])
        if g["diversity"] and any(api.dist(c, q) < g["diversity"] for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if g["preserve_parent"] else [])
    if not cands:
        return {"submitted": False, "successor": None, "outcome": "NO_CANDIDATES", "n_candidates": 0}
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    stages = (g["s1"], g["s2"], g["s3"])
    keep = (g["keep1"], g["keep2"], 0.0)
    pidx = len(cands) - 1 if g["preserve_parent"] else None
    parent_s1 = None
    for k, n in enumerate(stages):
        for i in alive:
            start = len(scores[i])
            scores[i] += api.score(cands[i], "main", start, start + n)
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive}
        if k == 0 and g["early_abort"] > 0:
            if pidx is None:
                parent_s1 = sum(api.score(parent, "main", 0, n)) / n
                ref = parent_s1
            else:
                ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + g["early_abort"]:
                return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": len(props)}
    pc = api.score(parent, "conf", 0, g["conf_n"])
    bc = api.score(cands[best], "conf", 0, g["conf_n"])
    diffs = [b - p for b, p in zip(bc, pc)]
    m = sum(diffs) / len(diffs)
    sd = statistics.stdev(diffs) if len(diffs) > 1 else 0.0
    se = sd / math.sqrt(len(diffs)) if len(diffs) > 0 else 0.0
    if m > g["accept_margin"] and m - se > 0 and m < 2 * g["accept_margin"] + se:
        extra = max(1, g["conf_n"] // 2)
        pc2 = api.score(parent, "conf", g["conf_n"], g["conf_n"] + extra)
        bc2 = api.score(cands[best], "conf", g["conf_n"], g["conf_n"] + extra)
        diffs = diffs + [b - p for b, p in zip(bc2, pc2)]
        m = sum(diffs) / len(diffs)
        sd = statistics.stdev(diffs) if len(diffs) > 1 else 0.0
        se = sd / math.sqrt(len(diffs))
    sub = m > g["accept_margin"] and m - se > 0
    return {"submitted": sub, "successor": cands[best] if sub else None, "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
