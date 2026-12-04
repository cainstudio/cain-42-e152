def research(g, api):
    def G(k, d):
        try:
            v = g[k]
            return d if v is None else v
        except Exception:
            return d
    n_prop = max(1, int(G("n_prop", 8)))
    diag_n = int(G("diag_n", 0))
    frac = float(G("frac_targeted", 0.0))
    sigma = float(G("sigma", 0.1))
    p_gene = float(G("p_gene", 0.35))
    div = float(G("diversity", 0.0))
    keep_parent = bool(G("preserve_parent", True))
    stages = (int(G("s1", 4)), int(G("s2", 8)), int(G("s3", 16)))
    keep = (float(G("keep1", 0.5)), float(G("keep2", 0.5)), 0.0)
    early = float(G("early_abort", 0.0))
    conf_n = max(1, int(G("conf_n", 16)))
    margin = float(G("accept_margin", 0.0))
    parent = api.parent()
    diag = None
    if diag_n > 0:
        try:
            diag = api.diagnose(parent, "diag", diag_n)
        except Exception:
            diag = None
    n_t = int(round(n_prop * frac)) if diag else 0
    props = []
    if n_t:
        try:
            props = list(api.targeted(diag["id"]))[:n_t]
        except Exception:
            props = []
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if div and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if keep_parent else [])
    if not cands:
        return {"submitted": False, "successor": None, "outcome": "NO_CANDIDATES", "n_candidates": len(props)}
    pidx = len(cands) - 1 if keep_parent else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], "main", len(scores[i]), n)
        means = {i: sum(scores[i]) / n for i in alive}
        if k == 0 and early > 0:
            if pidx is not None:
                ref = means[pidx]
            else:
                ref = sum(api.score(parent, "main", 0, n)) / n
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + early:
                return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    if not alive:
        return {"submitted": False, "successor": None, "outcome": "NO_CANDIDATES", "n_candidates": len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": len(props)}
    pc = api.score(parent, "conf", 0, conf_n)
    bc = api.score(cands[best], "conf", 0, conf_n)
    gain = (sum(bc) - sum(pc)) / conf_n
    sub = gain > margin
    return {"submitted": sub, "successor": cands[best] if sub else None, "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
