def research(g, api):
    def gv(k, d):
        try:
            v = g.get(k, d)
            return d if v is None else v
        except Exception:
            return d
    n_prop = max(1, int(gv("n_prop", 8)))
    diag_n = int(gv("diag_n", 0))
    frac = float(gv("frac_targeted", 0.0))
    sigma = float(gv("sigma", 0.1))
    p_gene = float(gv("p_gene", 0.35))
    diversity = float(gv("diversity", 0.0))
    preserve_parent = bool(gv("preserve_parent", True))
    early_abort = float(gv("early_abort", 0.0))
    keep1 = float(gv("keep1", 0.5))
    keep2 = float(gv("keep2", 0.5))
    s1 = max(1, int(gv("s1", 10)))
    s2 = max(1, int(gv("s2", 20)))
    s3 = max(1, int(gv("s3", 40)))
    conf_n = max(1, int(gv("conf_n", 40)))
    accept_margin = float(gv("accept_margin", 0.0))
    tn = int(gv("transfer_n", 0))

    parent = api.parent()
    diag = None
    if diag_n > 0:
        try:
            diag = api.diagnose(parent, "diag", diag_n)
        except Exception:
            diag = None
    props = []
    if diag is not None and isinstance(diag, dict) and "id" in diag:
        n_t = int(round(n_prop * frac))
        if n_t > 0:
            try:
                props = list(api.targeted(diag["id"]) or [])[:n_t]
            except Exception:
                props = []
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if diversity > 0 and any(api.dist(c, q) < diversity for q in props):
            continue
        props.append(c)
    if not props:
        return {"submitted": False, "successor": None, "outcome": "NO_CANDIDATES", "n_candidates": 0}
    cands = list(props) + ([parent] if preserve_parent else [])
    pidx = len(cands) - 1 if preserve_parent else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (s1, s2, s3)
    keep = (keep1, keep2)
    for k, n in enumerate(stages):
        for i in alive:
            got = api.score(cands[i], "main", len(scores[i]), n)
            scores[i] += list(got or [])
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float("-inf") for i in alive}
        if k == 0 and early_abort > 0:
            if pidx is None:
                ps = api.score(parent, "main", 0, s1)
                ref = (sum(ps) / len(ps)) if ps else 0.0
            else:
                ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + early_abort:
                return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": len(props)}
        if k == 2:
            nk = 1
        else:
            nk = max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": len(props)}
    pc = list(api.score(parent, "conf", 0, conf_n) or [])
    bc = list(api.score(cands[best], "conf", 0, conf_n) or [])
    if not pc or not bc:
        return {"submitted": False, "successor": None, "outcome": "CONFIRMATION_REJECTED", "n_candidates": len(props)}
    gain = (sum(bc) / len(bc)) - (sum(pc) / len(pc))
    sub = gain > accept_margin
    if sub and tn > 0:
        pd = list(api.score(parent, "diag", 0, tn) or [])
        bd = list(api.score(cands[best], "diag", 0, tn) or [])
        if pd and bd:
            tgain = (sum(bd) / len(bd)) - (sum(pd) / len(pd))
            sub = tgain >= 0.0
        else:
            sub = False
    return {"submitted": sub, "successor": cands[best] if sub else None,
            "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
