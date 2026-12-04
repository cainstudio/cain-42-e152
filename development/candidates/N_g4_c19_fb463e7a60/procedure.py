"""G1 research procedure: G0 with a noise-aware confirmation gate (focus K) and defensive gene access."""

import math


def _gene(g, key, default):
    try:
        return g.get(key, default)
    except Exception:
        return default


def research(g, api):
    z_gate = _gene(g, "z_gate", 1.0)
    parent = api.parent()
    diag = None
    if _gene(g, "diag_n", 0) > 0:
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
    pc = api.score(parent, "conf", 0, g["conf_n"])
    bc = api.score(cands[best], "conf", 0, g["conf_n"])
    diffs = [b - p for b, p in zip(bc, pc)]
    n_c = len(diffs)
    gain = sum(diffs) / n_c
    if n_c > 1:
        mu = gain
        var = sum((d - mu) ** 2 for d in diffs) / (n_c - 1)
        se = math.sqrt(var / n_c)
    else:
        se = 0.0
    sub = gain > g["accept_margin"] + z_gate * se
    return {"submitted": sub, "successor": cands[best] if sub else None,
            "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
