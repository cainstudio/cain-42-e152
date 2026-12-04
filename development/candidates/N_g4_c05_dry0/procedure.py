def research(g, api):
    parent = api.parent()
    diag = None
    diag_n = g.get("diag_n", 0)
    if diag_n > 0:
        diag = api.diagnose(parent, "diag", diag_n)
    n_t = int(round(g.get("n_prop", 0) * g.get("frac_targeted", 0.0))) if diag else 0
    props = api.targeted(diag["id"])[:n_t] if n_t else []
    n_prop = g.get("n_prop", 0)
    sigma = g.get("sigma", 0.1)
    p_gene = g.get("p_gene", 0.35)
    div = g.get("diversity", 0.0)
    tries = 0
    while len(props) < n_prop and tries < 20 * max(1, n_prop):
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if div and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    preserve = g.get("preserve_parent", True)
    cands = props + ([parent] if preserve else [])
    if not cands:
        return {"submitted": False, "successor": None, "outcome": "NO_CANDIDATES", "n_candidates": 0}
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    stages = (g.get("s1", 8), g.get("s2", 16), g.get("s3", 32))
    keep = (g.get("keep1", 0.5), g.get("keep2", 0.5), 0.0)
    pidx = len(cands) - 1 if preserve else None
    parent_s1 = None
    early = g.get("early_abort", 0.0)
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], "main", len(scores[i]), n)
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive}
        sems = {}
        for i in alive:
            s = scores[i]
            m = means[i]
            var = sum((x - m) ** 2 for x in s) / max(1, len(s) - 1)
            sems[i] = math.sqrt(var / max(1, len(s)))
        lcb = {i: means[i] - sems[i] for i in alive}
        if k == 0 and early > 0:
            if pidx is not None:
                ref = means[pidx]
            else:
                if parent_s1 is None:
                    ps = api.score(parent, "main", 0, n)
                    parent_s1 = sum(ps) / len(ps)
                ref = parent_s1
            rivals = [v for i, v in means.items() if i != pidx]
            if not rivals or max(rivals) < ref + early:
                return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-lcb[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": len(props)}
    conf_n = g.get("conf_n", 32)
    pc = api.score(parent, "conf", 0, conf_n)
    bc = api.score(cands[best], "conf", 0, conf_n)
    gain = (sum(bc) - sum(pc)) / conf_n
    sub = gain > g.get("accept_margin", 0.0)
    return {"submitted": sub, "successor": cands[best] if sub else None,
            "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
