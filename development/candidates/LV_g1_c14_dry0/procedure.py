"""G1 research procedure: parent E150 pipeline with paired-z confirmation and budget-guarded extension."""

import math
import statistics


def _z(d):
    n = len(d)
    gain = sum(d) / n
    if n < 2:
        return gain, 0.0
    sd = statistics.stdev(d)
    if sd <= 0:
        return gain, (float("inf") if gain > 0 else 0.0)
    return gain, gain / (sd / math.sqrt(n))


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
    alive, scores = list(range(len(cands))), {i: [] for i in range(len(cands))}
    stages, keep = (g["s1"], g["s2"], g["s3"]), (g["keep1"], g["keep2"], 0.0)
    pidx = len(cands) - 1 if g["preserve_parent"] else None
    parent_s1 = None
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], "main", len(scores[i]), n)
        means = {i: sum(scores[i]) / n for i in alive}
        if k == 0 and g["early_abort"] > 0:
            parent_s1 = parent_s1 if pidx is not None else sum(api.score(parent, "main", 0, n)) / n
            ref = means[pidx] if pidx is not None else parent_s1
            if max(v for i, v in means.items() if i != pidx) < ref + g["early_abort"]:
                return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": len(props)}
    n_conf = g["conf_n"]
    pc = api.score(parent, "conf", 0, n_conf)
    bc = api.score(cands[best], "conf", 0, n_conf)
    d = [b - p for b, p in zip(bc, pc)]
    gain, z = _z(d)
    z_min = g.get("z_min", 1.0)
    extra = g.get("conf_extra", 0)
    if gain > g["accept_margin"] and 0 <= z < z_min and extra > 0:
        left = api.budget()["left"]
        m = min(extra, left // 4)
        if m > 0:
            pe = api.score(parent, "conf", n_conf, n_conf + m)
            be = api.score(cands[best], "conf", n_conf, n_conf + m)
            d = d + [b - p for b, p in zip(be, pe)]
            gain, z = _z(d)
    sub = gain > g["accept_margin"] and z >= z_min
    return {"submitted": sub, "successor": cands[best] if sub else None,
            "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
