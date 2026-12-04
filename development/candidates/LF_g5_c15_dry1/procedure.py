def research(g, api):
    parent = api.parent()
    diag = None
    if g['diag_n'] > 0:
        try:
            diag = api.diagnose(parent, 'diag', g['diag_n'])
        except Exception:
            diag = None
    n_t = int(round(g['n_prop'] * g['frac_targeted'])) if diag else 0
    props = []
    if n_t and diag is not None:
        try:
            props = list(api.targeted(diag['id'])[:n_t])
        except Exception:
            props = []
    scales = (0.5, 1.0, 2.0)
    tries = 0
    while len(props) < g['n_prop'] and tries < 20 * max(1, g['n_prop']):
        s = scales[tries % len(scales)] * g['sigma']
        tries += 1
        c = api.jitter(parent, s, genes=True, p_gene=g['p_gene'])
        if g['diversity'] and any(api.dist(c, q) < g['diversity'] for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if g['preserve_parent'] else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if g['preserve_parent'] else None
    scores = {i: [] for i in range(len(cands))}
    alive = list(range(len(cands)))
    stages = (g['s1'], g['s2'], g['s3'])
    keep = (g['keep1'], g['keep2'])
    cum = 0
    for k, n in enumerate(stages):
        cum += max(1, int(n))
        for i in alive:
            if cum > len(scores[i]):
                scores[i] += list(api.score(cands[i], 'main', len(scores[i]), cum))
        means = {i: (sum(scores[i]) / len(scores[i]) if scores[i] else float('-inf')) for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is not None:
                ref = means[pidx]
            else:
                ps = list(api.score(parent, 'main', 0, cum))
                ref = sum(ps) / len(ps) if ps else float('-inf')
            others = [means[i] for i in alive if i != pidx]
            if others and max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(2, int(g['conf_n']))
    pc = list(api.score(parent, 'conf', 0, conf_n))
    bc = list(api.score(cands[best], 'conf', 0, conf_n))
    m = min(len(pc), len(bc))
    d = [bc[j] - pc[j] for j in range(m)]
    if m == 0:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    gain = sum(d) / m
    h = m // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = gain > g['accept_margin'] and halves_ok
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
