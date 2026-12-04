def research(g, api):
    parent = api.parent()
    n_prop = max(1, int(g.get('n_prop', 4)))
    dn = int(g.get('diag_n', 0))
    diag = None
    if dn > 0:
        diag = api.diagnose(parent, 'diag', dn)
    props = []
    if isinstance(diag, dict) and 'id' in diag:
        n_t = int(round(n_prop * float(g.get('frac_targeted', 0.5))))
        tl = api.targeted(diag['id']) or []
        props = list(tl)[:max(0, n_t)]
    pool, tries = [], 0
    while len(pool) < int(g.get('pool_mult', 3)) * n_prop and tries < 40 * n_prop:
        tries += 1
        pool.append(api.jitter(parent, float(g.get('sigma', 0.1)), genes=True, p_gene=float(g.get('p_gene', 0.35))))
    while len(props) < n_prop and pool:
        best_i = max(range(len(pool)), key=lambda i: min(api.dist(pool[i], q) for q in props + [parent]))
        props.append(pool.pop(best_i))
    preserve = bool(g.get('preserve_parent', True))
    cands = list(props) + ([parent] if preserve else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': len(props)}
    m = len(cands)
    pidx = m - 1 if preserve else None
    alive = list(range(m))
    scores = {i: [] for i in range(m)}
    stages = (int(g.get('s1', 4)), int(g.get('s2', 8)), int(g.get('s3', 16)))
    keep = (float(g.get('keep1', 0.5)), float(g.get('keep2', 0.5)))
    for k, n in enumerate(stages):
        n = max(1, int(n))
        for i in alive:
            left = api.budget()['left']
            if left < n:
                return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_STOP', 'n_candidates': len(props)}
            start = len(scores[i])
            scores[i] += list(api.score(cands[i], 'main', start, start + n))
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive if scores[i]}
        if k == 0 and float(g.get('early_abort', 0)) > 0 and preserve and pidx in means:
            ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + float(g.get('early_abort', 0)):
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        if k < 2:
            nk = max(1, int(round(len(alive) * keep[k])))
        else:
            nk = 1
        alive = sorted(alive, key=lambda i: (-means.get(i, float('-inf')), i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(2, int(g.get('conf_n', 8)))
    if api.budget()['left'] < 2 * conf_n:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_STOP', 'n_candidates': len(props)}
    pc = list(api.score(parent, 'conf', 0, conf_n))
    bc = list(api.score(cands[best], 'conf', 0, conf_n))
    d = [b - p for b, p in zip(bc, pc)]
    gain = sum(d) / len(d) if d else 0.0
    h = len(d) // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = gain > float(g.get('accept_margin', 0.0)) and halves_ok
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
