def research(g, api):
    def gp(k, d):
        try:
            v = g.get(k, d)
            return d if v is None else v
        except Exception:
            return d
    diag_n = int(gp("diag_n", 0))
    n_prop = int(gp("n_prop", 4))
    frac_targeted = float(gp("frac_targeted", 0.0))
    sigma = float(gp("sigma", 0.1))
    p_gene = float(gp("p_gene", 0.35))
    diversity = float(gp("diversity", 0.0))
    preserve_parent = bool(gp("preserve_parent", True))
    s1 = int(gp("s1", 8))
    s2 = int(gp("s2", 16))
    s3 = int(gp("s3", 32))
    keep1 = float(gp("keep1", 0.5))
    keep2 = float(gp("keep2", 0.5))
    early_abort = float(gp("early_abort", 0.0))
    conf_n = int(gp("conf_n", 32))
    accept_margin = float(gp("accept_margin", 0.0))
    parent = api.parent()
    diag = None
    if diag_n > 0:
        diag = api.diagnose(parent, "diag", diag_n)
    n_t = int(round(n_prop * frac_targeted)) if diag else 0
    props = []
    if n_t and diag:
        try:
            props = list(api.targeted(diag["id"])[:n_t])
        except Exception:
            props = []
    tries = 0
    while len(props) < n_prop and tries < 20 * max(1, n_prop):
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if diversity and any(api.dist(c, q) < diversity for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if preserve_parent else [])
    if not cands:
        return {"submitted": False, "successor": None, "outcome": "NO_CANDIDATES", "n_candidates": 0}
    pidx = len(cands) - 1 if preserve_parent else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (s1, s2, s3)
    keep = (keep1, keep2, 0.0)
    parent_s1 = None
    for k, n in enumerate(stages):
        if n <= 0:
            break
        for i in alive:
            scores[i] += api.score(cands[i], "main", len(scores[i]), n)
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive if scores[i]}
        if not means:
            return {"submitted": False, "successor": None, "outcome": "NO_SCORES", "n_candidates": len(props)}
        if k == 0 and early_abort > 0:
            if parent_s1 is None:
                parent_s1 = sum(api.score(parent, "main", 0, n)) / n
            ref = means[pidx] if (pidx is not None and pidx in means) else parent_s1
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + early_abort:
                return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": len(props)}
    pc = api.score(parent, "conf", 0, conf_n)
    bc = api.score(cands[best], "conf", 0, conf_n)
    gain = (sum(bc) - sum(pc)) / conf_n
    sub = gain > accept_margin
    return {"submitted": sub, "successor": cands[best] if sub else None, "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
