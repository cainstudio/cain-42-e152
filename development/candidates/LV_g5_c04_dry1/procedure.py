def research(g, api):
    parent = api.parent()
    diag = None
    if g.get('diag_n', 0) > 0:
        diag = api.diagnose(parent, 'diag', g['diag_n'])
    n_t = int(round(g['n_prop'] * g['frac_targeted'])) if diag else 0
    props = list(api.targeted(diag['id'])[:n_t]) if n_t else []
    tries = 0
    while len(props) < g['n_prop'] and tries < 20 * max(1, g['n_prop']):
        tries += 1
        c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        if g['diversity'] and any(api.dist(c, q) < g['diversity'] for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if g['preserve_parent'] else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if g['preserve_parent'] else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (g['s1'], g['s2'], g['s3'])
    keep = (g['keep1'], g['keep2'], 0.0)
    means = {i: float('-inf') for i in alive}
    for k, n in enumerate(stages):
        n = int(n)
        if n <= 0:
            continue
        for i in alive:
            start = len(scores[i])
            scores[i] += list(api.score(cands[i], 'main', start, start + n))
        means = {i: (sum(scores[i]) / len(scores[i]) if scores[i] else float('-inf')) for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is not None:
                ref = means[pidx]
            else:
                ps = list(api.score(parent, 'main', 0, n))
                ref = sum(ps) / len(ps) if ps else float('-inf')
            others = [v for i, v in means.items() if i != pidx]
            if not others:
                return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': len(props)}
            if max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    if not alive:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, int(g['conf_n']))
    pc = list(api.score(parent, 'conf', 0, conf_n))
    bc = list(api.score(cands[best], 'conf', 0, conf_n))
    denom = max(1, min(len(pc), len(bc)))
    gain = (sum(bc[:denom]) - sum(pc[:denom])) / denom
    sub = gain > g['accept_margin']
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
