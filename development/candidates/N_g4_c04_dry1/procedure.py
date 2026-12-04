def research(g, api):
    parent = api.parent()
    diag = None
    if g['diag_n'] > 0:
        diag = api.diagnose(parent, 'diag', g['diag_n'])
    n_t = int(round(g['n_prop'] * g['frac_targeted'])) if diag else 0
    props = list(api.targeted(diag['id'])[:n_t]) if n_t else []
    tries = 0
    scales = (0.5, 1.0, 1.5)
    while len(props) < g['n_prop'] and tries < 20 * max(1, g['n_prop']):
        s = scales[tries % 3]
        tries += 1
        c = api.jitter(parent, g['sigma'] * s, genes=True, p_gene=g['p_gene'])
        if g['diversity'] and any(api.dist(c, q) < g['diversity'] for q in props + [parent]):
            continue
        props.append(c)
    use_parent = bool(g['preserve_parent']) or not props
    cands = props + ([parent] if use_parent else [])
    pidx = len(cands) - 1 if use_parent else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    stages = (g['s1'], g['s2'], g['s3'])
    keep = (g['keep1'], g['keep2'], 0.0)
    parent_s1 = None
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += list(api.score(cands[i], 'main', len(scores[i]), len(scores[i]) + n))
        means = {i: (sum(scores[i]) / len(scores[i]) if scores[i] else 0.0) for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is None:
                parent_s1 = sum(api.score(parent, 'main', 0, n)) / max(1, n)
                ref = parent_s1
            else:
                ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        if not alive:
            break
    if not alive:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, int(g['conf_n']))
    pc = api.score(parent, 'conf', 0, conf_n)
    bc = api.score(cands[best], 'conf', 0, conf_n)
    gain = (sum(bc) - sum(pc)) / conf_n
    sub = gain > g['accept_margin']
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
