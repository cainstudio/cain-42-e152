def research(g, api):
    parent = api.parent()
    n_prop = max(1, int(g.get("n_prop", 1)))
    diag = None
    diag_n = int(g.get("diag_n", 0) or 0)
    if diag_n > 0:
        try:
            diag = api.diagnose(parent, "diag", diag_n)
        except Exception:
            diag = None
    props = []
    if diag and diag.get("id") is not None:
        n_t = int(round(n_prop * float(g.get("frac_targeted", 0.0))))
        try:
            tlist = list(api.targeted(diag["id"]) or [])
        except Exception:
            tlist = []
        props = tlist[:max(0, n_t)]
    tries = 0
    sigma = float(g.get("sigma", 0.1))
    p_gene = float(g.get("p_gene", 0.35))
    div = float(g.get("diversity", 0.0) or 0.0)
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if div > 0 and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    cands = list(props)
    preserve = bool(g.get("preserve_parent", False))
    if preserve:
        cands.append(parent)
    if not cands:
        return {"submitted": False, "successor": None, "outcome": "NO_CANDIDATES", "n_candidates": 0}
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (int(g.get("s1", 0)), int(g.get("s2", 0)), int(g.get("s3", 0)))
    keep = (float(g.get("keep1", 0.5)), float(g.get("keep2", 0.5)), 0.0)
    early = float(g.get("early_abort", 0.0) or 0.0)
    ran_any = False
    for k, n in enumerate(stages):
        if n <= 0:
            continue
        ran_any = True
        for i in alive:
            scores[i] = scores[i] + list(api.score(cands[i], "main", len(scores[i]), len(scores[i]) + n))
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float("-inf") for i in alive}
        if k == 0 and early > 0:
            if pidx is not None:
                ref = means[pidx]
            else:
                ps = list(api.score(parent, "main", 0, n))
                ref = (sum(ps) / len(ps)) if ps else float("-inf")
            others = [means[i] for i in alive if i != pidx]
            if others and max(others) < ref + early:
                return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": len(props)}
        if k == 2:
            nk = 1
        else:
            nk = max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    if not ran_any or not alive:
        best = len(cands) - 1 if preserve else 0
    else:
        best = alive[0]
    if pidx is not None and best == pidx:
        return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": len(props)}
    conf_n = max(1, int(g.get("conf_n", 1)))
    pc = list(api.score(parent, "conf", 0, conf_n))
    bc = list(api.score(cands[best], "conf", 0, conf_n))
    denom = max(1, min(len(pc), len(bc)) if pc and bc else conf_n)
    gain = (sum(bc[:denom]) - sum(pc[:denom])) / denom if (pc and bc) else float("-inf")
    sub = gain > float(g.get("accept_margin", 0.0))
    return {"submitted": sub, "successor": cands[best] if sub else None, "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
