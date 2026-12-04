def research(g, api):
    parent = api.parent()
    n_prop = max(1, int(g['n_prop']))
    diag = api.diagnose(parent, 'diag', g['diag_n']) if g['diag_n'] > 0 else None
    n_t = int(round(n_prop * g['frac_targeted'])) if diag else 0
    props = list(api.targeted(diag['id'])[:n_t]) if n_t else []
    pool, tries = [], 0
    while len(pool) < g['pool_mult'] * n_prop and tries < 40 * n_prop:
        tries += 1
        pool.append(api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene']))
    while len(props) < n_prop and pool:
        best_i = max(range(len(pool)), key=lambda i: min(api.dist(pool[i], q) for q in props + [parent]))
        props.append(pool.pop(best_i))
    preserve = bool(g['preserve_parent'])
    cands = props + ([parent] if preserve else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': len(props)}
    m = len(cands)
    pidx = m - 1 if preserve else None
    alive = list(range(m))
    scores = {i: [] for i in range(m)}
    stages = (g['s1'], g['s2'], g['s3'])
    keep = (g['keep1'], g['keep2'])
    for k, n in enumerate(stages):
        n = max(1, int(n))
        for i in alive:
            start = len(scores[i])
            scores[i] += list(api.score(cands[i], 'main', start, start + n))
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive if scores[i]}
        if k == 0 and g['early_abort'] > 0 and preserve and pidx in means:
            ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = max(1, int(round(len(alive) * keep[k]))) if k < 2 else 1
        alive = sorted(alive, key=lambda i: (-means.get(i, float('-inf')), i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(2, int(g['conf_n']))
    pc = list(api.score(parent, 'conf', 0, conf_n))
    bc = list(api.score(cands[best], 'conf', 0, conf_n))
    d = [b - p for b, p in zip(bc, pc)]
    gain = sum(d) / len(d) if d else 0.0
    h = len(d) // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = gain > g['accept_margin'] and halves_ok
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
