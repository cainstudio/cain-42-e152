def research(g, api):
    G = lambda k, d: g[k] if k in g else d
    parent = api.parent()
    diag_n = int(G('diag_n', 0))
    n_prop = int(G('n_prop', 8))
    frac = float(G('frac_targeted', 0.0))
    sigma = float(G('sigma', 0.1))
    p_gene = float(G('p_gene', 0.35))
    div = float(G('diversity', 0.0))
    preserve = bool(G('preserve_parent', True))
    early = float(G('early_abort', 0.0))
    accept = float(G('accept_margin', 0.0))
    conf_n = int(G('conf_n', 16))
    stages = (int(G('s1', 4)), int(G('s2', 8)), int(G('s3', 16)))
    keep = (float(G('keep1', 0.5)), float(G('keep2', 0.5)), 0.0)
    props = []
    try:
        if diag_n > 0:
            diag = api.diagnose(parent, 'diag', diag_n)
            n_t = int(round(n_prop * frac))
            if n_t > 0:
                props = list(api.targeted(diag['id']))[:n_t]
    except Exception as e:
        if 'BudgetExceeded' in str(type(e)):
            raise
        props = []
    tries = 0
    while len(props) < n_prop and tries < 20 * max(n_prop, 1):
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if div and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if preserve else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], 'main', len(scores[i]), n)
        means = {i: sum(scores[i]) / max(len(scores[i]), 1) for i in alive}
        if k == 0 and early > 0:
            if pidx is None:
                ref = sum(api.score(parent, 'main', 0, n)) / max(n, 1)
            else:
                ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + early:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    pc = api.score(parent, 'conf', 0, conf_n)
    bc = api.score(cands[best], 'conf', 0, conf_n)
    gain = (sum(bc) - sum(pc)) / max(conf_n, 1)
    sub = gain > accept
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
