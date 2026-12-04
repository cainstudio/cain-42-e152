def research(g, api):
    parent = api.parent()
    diag = None
    if g["diag_n"] > 0:
        diag = api.diagnose(parent, "diag", g["diag_n"])
    n_t = int(round(g["n_prop"] * g["frac_targeted"])) if diag else 0
    props = api.targeted(diag["id"])[:n_t] if n_t else []
    need = g["n_prop"] - len(props)
    pool = [api.jitter(parent, g["sigma"], genes=True, p_gene=g["p_gene"]) for _ in range(4 * max(need, 0))]
    while len(props) < g["n_prop"] and pool:
        def md(c):
            return min((api.dist(c, q) for q in props), default=float("inf"))
        ok = [c for c in pool if md(c) >= g["diversity"]] if g["diversity"] else pool
        best = max(ok or pool, key=md)
        pool = [c for c in pool if c is not best]
        props.append(best)
    tries = 0
    while len(props) < g["n_prop"] and tries < 20 * g["n_prop"]:
        tries += 1
        props.append(api.jitter(parent, g["sigma"], genes=True, p_gene=g["p_gene"]))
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
    gain = (sum(bc) - sum(pc)) / g["conf_n"]
    sub = gain > g["accept_margin"]
    return {"submitted": sub, "successor": cands[best] if sub else None, "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
