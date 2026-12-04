import math

def research(g, api):
    parent = api.parent()
    diag = None
    if g["diag_n"] > 0:
        try:
            diag = api.diagnose(parent, "diag", g["diag_n"])
        except Exception:
            diag = None
    n_t = int(round(g["n_prop"] * g["frac_targeted"])) if diag else 0
    props = []
    if n_t:
        try:
            props = list(api.targeted(diag["id"]) or [])[:n_t]
        except Exception:
            props = []
    tries = 0
    while len(props) < g["n_prop"] and tries < 20 * max(1, g["n_prop"]):
        tries += 1
        c = api.jitter(parent, g["sigma"], genes=True, p_gene=g["p_gene"])
        if g["diversity"] and any(api.dist(c, q) < g["diversity"] for q in props):
            continue
        props.append(c)
    if not props:
        return {"submitted": False, "successor": None, "outcome": "NO_PROPOSALS", "n_candidates": 0}
    preserve = bool(g["preserve_parent"])
    cands = props + ([parent] if preserve else [])
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    stages = (g["s1"], g["s2"], g["s3"])
    keep = (g["keep1"], g["keep2"], 0.0)
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += list(api.score(cands[i], "main", len(scores[i]), n))
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive if scores[i]}
        if not means:
            return {"submitted": False, "successor": None, "outcome": "NO_SCORES", "n_candidates": len(props)}
        if k == 0 and g["early_abort"] > 0:
            if pidx is not None and pidx in means:
                ref = means[pidx]
            else:
                ps = list(api.score(parent, "main", 0, n))
                ref = sum(ps) / len(ps) if ps else float('-inf')
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + g["early_abort"]:
                return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means.get(i, float('-inf')), i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": len(props)}
    conf_n = int(g["conf_n"])
    if conf_n < 2:
        return {"submitted": False, "successor": None, "outcome": "CONF_TOO_SMALL", "n_candidates": len(props)}
    pc = list(api.score(parent, "conf", 0, conf_n))
    bc = list(api.score(cands[best], "conf", 0, conf_n))
    diffs = [b - p for b, p in zip(bc, pc)]
    if len(diffs) < 2:
        return {"submitted": False, "successor": None, "outcome": "CONF_TOO_SMALL", "n_candidates": len(props)}
    m = sum(diffs) / len(diffs)
    var = sum((d - m) ** 2 for d in diffs) / (len(diffs) - 1)
    se = math.sqrt(var / len(diffs))
    z = g.get("z_gate", 1.0)
    sub = m > g["accept_margin"] + z * se
    return {"submitted": sub, "successor": cands[best] if sub else None, "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
