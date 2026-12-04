def research(g, api):
    parent = api.parent()
    n_prop = max(1, int(g["n_prop"]))
    diag = None
    if g["diag_n"] > 0:
        diag = api.diagnose(parent, "diag", g["diag_n"])
    n_t = int(round(n_prop * g["frac_targeted"])) if diag else 0
    props = list(api.targeted(diag["id"]) or [])[:n_t] if n_t else []
    tries = 0
    thr = g["diversity"]
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, g["sigma"], genes=True, p_gene=g["p_gene"])
        if thr and any(api.dist(c, q) < thr for q in props):
            if tries % (2 * n_prop) == 0:
                thr = thr * 0.5
            continue
        props.append(c)
    cands = props + ([parent] if g["preserve_parent"] else [])
    if not cands:
        cands = [parent]
    pidx = len(cands) - 1 if g["preserve_parent"] else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    s1 = max(1, int(g["s1"]))
    s2 = max(s1 + 1, int(g["s2"]))
    s3 = max(s2 + 1, int(g["s3"]))
    stages = (s1, s2, s3)
    keep = (g["keep1"], g["keep2"], 0.0)
    parent_s1 = None
    for k, n in enumerate(stages):
        for i in alive:
            need = n - len(scores[i])
            if need > 0:
                scores[i] += list(api.score(cands[i], "main", len(scores[i]), n))
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float("-inf") for i in alive}
        if k == 0 and g["early_abort"] > 0:
            if pidx is None:
                ps = list(api.score(parent, "main", 0, n))
                parent_s1 = (sum(ps) / len(ps)) if ps else float("-inf")
                ref = parent_s1
            else:
                ref = means.get(pidx, float("-inf"))
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + g["early_abort"]:
                return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": len(props)}
        if k == 2:
            nk = 1
        else:
            nk = max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    if not alive:
        return {"submitted": False, "successor": None, "outcome": "CONFIRMATION_REJECTED", "n_candidates": len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": len(props)}
    conf_n = max(1, int(g["conf_n"]))
    pc = list(api.score(parent, "conf", 0, conf_n))
    bc = list(api.score(cands[best], "conf", 0, conf_n))
    gain = (sum(bc) - sum(pc)) / conf_n
    sub = gain > g["accept_margin"]
    return {"submitted": sub, "successor": cands[best] if sub else None,
            "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
