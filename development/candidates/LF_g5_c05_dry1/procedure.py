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
    if n_t:
        try:
            props = list(api.targeted(diag['id']))[:n_t]
        except Exception:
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
    pidx = len(cands) - 1 if g['preserve_parent'] else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (g['s1'], g['s2'], g['s3'])
    keep = (g['keep1'], g['keep2'])
    reserve = 2 * g['conf_n']
    for k, n in enumerate(stages):
        avail = api.budget()['left'] - reserve
        if avail < len(alive):
            return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_LOW', 'n_candidates': len(props)}
        n = min(n, avail // len(alive))
        if n <= 0:
            return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_LOW', 'n_candidates': len(props)}
        for i in alive:
            scores[i] += api.score(cands[i], 'main', len(scores[i]), len(scores[i]) + n)
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive}
        if k == 0 and g['early_abort'] > 0 and len(alive) > 1:
            if pidx is not None:
                ref = means[pidx]
            else:
                if api.budget()['left'] - reserve < n:
                    ref = None
                else:
                    ref = sum(api.score(parent, 'main', 0, n)) / n
            others = [v for i, v in means.items() if i != pidx]
            if ref is not None and others and max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    try:
        pc = api.score(parent, 'conf', 0, g['conf_n'])
        bc = api.score(cands[best], 'conf', 0, g['conf_n'])
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_LOW', 'n_candidates': len(props)}
    d = [b - p for b, p in zip(bc, pc)]
    gain = sum(d) / max(1, len(d))
    h = len(d) // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = gain > g['accept_margin'] and halves_ok
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
