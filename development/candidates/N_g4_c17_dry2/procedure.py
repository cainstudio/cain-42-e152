def research(g, api):
    parent = api.parent()
    diag = None
    props = []
    n_t = 0
    if g['diag_n'] > 0:
        try:
            diag = api.diagnose(parent, 'diag', g['diag_n'])
            n_t = int(round(g['n_prop'] * g['frac_targeted'])) if diag else 0
            props = list(api.targeted(diag['id']))[:n_t] if n_t else []
        except Exception as e:
            if 'BudgetExceeded' in str(e):
                raise
            diag = None
            n_t = 0
            props = []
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
    alive, scores = list(range(len(cands))), {i: [] for i in range(len(cands))}
    stages, keep = (g['s1'], g['s2'], g['s3']), (g['keep1'], g['keep2'], 0.0)
    pidx = len(cands) - 1 if g['preserve_parent'] else None
    parent_s1 = None
    for k, n in enumerate(stages):
        n = max(0, int(n))
        if n > 0:
            for i in alive:
                scores[i] += api.score(cands[i], 'main', len(scores[i]), len(scores[i]) + n)
        means = {i: sum(scores[i]) / max(1, len(scores[i])) for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is not None:
                ref = means[pidx]
            else:
                parent_s1 = sum(api.score(parent, 'main', 0, max(1, n))) / max(1, n)
                ref = parent_s1
            challengers = [i for i in alive if i != pidx]
            if not challengers:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
            if max(means[i] for i in challengers) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        if not alive:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_ALIVE', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, int(g['conf_n']))
    pc = api.score(parent, 'conf', 0, conf_n)
    bc = api.score(cands[best], 'conf', 0, conf_n)
    gain = (sum(bc) - sum(pc)) / conf_n
    sub = gain > g['accept_margin']
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
