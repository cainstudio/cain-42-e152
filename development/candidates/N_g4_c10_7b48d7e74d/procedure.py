def research(g, api):
    parent = api.parent()
    diag = None
    dn = g.get('diag_n', 0)
    if dn > 0:
        diag = api.diagnose(parent, 'diag', dn)
    n_prop = max(1, int(g.get('n_prop', 1)))
    n_t = int(round(n_prop * g.get('frac_targeted', 0.0))) if diag else 0
    props = list(api.targeted(diag['id'])[:n_t]) if n_t else []
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        if g.get('diversity', 0) and any(api.dist(c, q) < g['diversity'] for q in props):
            continue
        props.append(c)
    preserve = bool(g.get('preserve_parent', True))
    cands = props + ([parent] if preserve else [])
    if not cands:
        cands = [parent]
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    stages = (g['s1'], g['s2'], g['s3'])
    keep = (g['keep1'], g['keep2'], 0.0)
    for k, n in enumerate(stages):
        n = max(1, int(n))
        for i in alive:
            scores[i] += api.score(cands[i], 'main', len(scores[i]), n)
        means = {i: sum(scores[i]) / n for i in alive}
        if k == 0 and g.get('early_abort', 0) > 0:
            ref = means[pidx] if pidx is not None else sum(api.score(parent, 'main', 0, n)) / n
            others = [v for i, v in means.items() if i != pidx]
            if not others or max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, int(g['conf_n']))
    pc = api.score(parent, 'conf', 0, conf_n)
    bc = api.score(cands[best], 'conf', 0, conf_n)
    gain = (sum(bc) - sum(pc)) / conf_n
    sub = gain > g['accept_margin']
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
