def research(g, api):
    parent = api.parent()
    diag = None
    diag_n = g.get('diag_n', 0)
    if diag_n > 0:
        diag = api.diagnose(parent, 'diag', diag_n)
    n_prop = int(g['n_prop'])
    n_t = int(round(n_prop * g.get('frac_targeted', 0.0))) if diag else 0
    props = []
    if n_t:
        try:
            props = list(api.targeted(diag['id']))[:n_t]
        except Exception:
            props = []
    tries = 0
    div = g.get('diversity', 0)
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        if div and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    preserve = g.get('preserve_parent', False)
    cands = props + ([parent] if preserve else [])
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (g['s1'], g['s2'], g['s3'])
    keep = (g['keep1'], g['keep2'], 0.0)
    pidx = len(cands) - 1 if preserve else None
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], 'main', len(scores[i]), n)
        means = {i: sum(scores[i]) / n for i in alive}
        if k == 0 and g.get('early_abort', 0) > 0:
            if pidx is None:
                ref = sum(api.score(parent, 'main', 0, n)) / n
            else:
                ref = means[pidx]
            if max(v for i, v in means.items() if i != pidx) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    pc = api.score(parent, 'conf', 0, g['conf_n'])
    bc = api.score(cands[best], 'conf', 0, g['conf_n'])
    gain = (sum(bc) - sum(pc)) / g['conf_n']
    sub = gain > g['accept_margin']
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
