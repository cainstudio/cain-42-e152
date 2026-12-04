def research(g, api):
    parent = api.parent()
    def left():
        return int(api.budget().get("left", 0))
    def gp(k, d):
        v = g.get(k, d)
        return d if v is None else v
    def mean(xs):
        xs = list(xs)
        return (sum(xs) / len(xs)) if xs else float("-inf")
    n_prop = max(0, int(gp("n_prop", 4)))
    diag_n = max(0, int(gp("diag_n", 0)))
    frac = float(gp("frac_targeted", 0.0))
    sigma = float(gp("sigma", 0.2))
    p_gene = float(gp("p_gene", 0.35))
    div = float(gp("diversity", 0.0))
    preserve = bool(gp("preserve_parent", True))
    early = float(gp("early_abort", 0.0))
    keep1 = float(gp("keep1", 0.5))
    keep2 = float(gp("keep2", 0.5))
    accept = float(gp("accept_margin", 0.0))
    conf_n = max(0, int(gp("conf_n", 0)))
    stages = (max(0, int(gp("s1", 0))), max(0, int(gp("s2", 0))), max(0, int(gp("s3", 0))))
    diag = None
    if diag_n > 0 and left() >= diag_n:
        diag = api.diagnose(parent, "diag", diag_n)
    props = []
    if diag is not None and isinstance(diag, dict) and "id" in diag:
        n_t = int(round(n_prop * frac))
        if n_t > 0:
            tg = api.targeted(diag["id"]) or []
            props = [c for c in list(tg)[:n_t] if c is not None]
    tries = 0
    while len(props) < n_prop and tries < 20 * max(1, n_prop):
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if c is None:
            continue
        if div and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if preserve else [])
    if not cands:
        return {"submitted": False, "successor": None, "outcome": "NO_CANDIDATES", "n_candidates": 0}
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    keep = (keep1, keep2, 0.0)
    for k, n in enumerate(stages):
        n = min(n, left() // max(1, len(alive)))
        if n <= 0:
            break
        for i in alive:
            scores[i] += list(api.score(cands[i], "main", len(scores[i]), len(scores[i]) + n) or [])
        means = {i: mean(scores[i]) for i in alive}
        if k == 0 and early > 0:
            if pidx is not None:
                ref = means[pidx]
            else:
                pv = list(api.score(parent, "main", 0, n) or [])
                ref = mean(pv)
            others = [v for i, v in means.items() if i != pidx]
            if not others or max(others) < ref + early:
                return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    if not alive:
        return {"submitted": False, "successor": None, "outcome": "NO_SURVIVOR", "n_candidates": len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": len(props)}
    cn = min(conf_n, left() // 2)
    if cn <= 0:
        return {"submitted": False, "successor": None, "outcome": "NO_BUDGET_CONFIRM", "n_candidates": len(props)}
    pc = list(api.score(parent, "conf", 0, cn) or [])
    bc = list(api.score(cands[best], "conf", 0, cn) or [])
    denom = max(1, min(len(pc), len(bc)))
    gain = (sum(bc[:denom]) - sum(pc[:denom])) / denom
    sub = gain > accept
    return {"submitted": sub, "successor": cands[best] if sub else None, "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
