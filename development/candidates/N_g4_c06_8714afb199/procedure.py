def research(g, api):
    from math import isfinite
    parent = api.parent()
    diag = None
    diag_n = g.get("diag_n", 0)
    if diag_n > 0:
        try:
            diag = api.diagnose(parent, "diag", diag_n)
        except BudgetExceeded:
            raise
        except Exception:
            diag = None
    frac = g.get("frac_targeted", 0.0)
    n_prop = g.get("n_prop", 1)
    n_t = int(round(n_prop * frac)) if diag else 0
    props = []
    if n_t:
        try:
            props = list(api.targeted(diag["id"])[:n_t])
        except BudgetExceeded:
            raise
        except Exception:
            props = []
    sigma = g.get("sigma", 0.1)
    p_gene = g.get("p_gene", 0.35)
    diversity = g.get("diversity", 0.0)
    tries = 0
    while len(props) < n_prop and tries < 20 * max(1, n_prop):
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if diversity and any(api.dist(c, q) < diversity for q in props):
            continue
        props.append(c)
    preserve = g.get("preserve_parent", True)
    cands = props + ([parent] if preserve else [])
    if not cands:
        return {"submitted": False, "successor": None, "outcome": "CANDIDATE_EMPTY", "n_candidates": 0}
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (g.get("s1", 4), g.get("s2", 8), g.get("s3", 16))
    keep = (g.get("keep1", 0.5), g.get("keep2", 0.5), 0.0)
    parent_s1 = None
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], "main", len(scores[i]), n)
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive if scores[i]}
        alive = [i for i in alive if i in means]
        if not alive:
            return {"submitted": False, "successor": None, "outcome": "CANDIDATE_EMPTY", "n_candidates": len(props)}
        if k == 0 and g.get("early_abort", 0) > 0:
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
    conf_n = g.get("conf_n", 16)
    pc = api.score(parent, "conf", 0, conf_n)
    bc = api.score(cands[best], "conf", 0, conf_n)
    gain = (sum(bc) - sum(pc)) / conf_n
    sub = isfinite(gain) and gain > g.get("accept_margin", 0.0)
    return {"submitted": sub, "successor": cands[best] if sub else None,
            "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
