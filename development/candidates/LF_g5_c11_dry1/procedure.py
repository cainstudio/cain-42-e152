def research(g, api):
    parent = api.parent()
    diag = None
    if g['diag_n'] > 0:
        diag = api.diagnose(parent, 'diag', g['diag_n'])
    has_diag = diag is not None and diag.get('id') is not None
    n_t = int(round(g['n_prop'] * g['frac_targeted'])) if has_diag else 0
    props = []
    if n_t:
        try:
            props = list(api.targeted(diag['id']) or [])[:n_t]
        except Exception:
            props = []
    thr = g['diversity']
    tries = 0
    while len(props) < g['n_prop'] and tries < 20 * g['n_prop']:
        tries += 1
        if thr and tries % (5 * g['n_prop']) == 0:
            thr = thr * 0.5
        c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        if thr and any(api.dist(c, q) < thr for q in props + [parent]):
            continue
        props.append(c)
    cands = props + ([parent] if g['preserve_parent'] else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    alive, scores = list(range(len(cands))), {i: [] for i in range(len(cands))}
    stages, keep = (g['s1'], g['s2'], g['s3']), (g['keep1'], g['keep2'], 0.0)
    pidx = len(cands) - 1 if g['preserve_parent'] else None
    parent_s1 = None
    cum = 0
    for k, n in enumerate(stages):
        if n <= 0:
            continue
        for i in alive:
            start = len(scores[i])
            scores[i] += api.score(cands[i], 'main', start, start + n)
        cum = cum + n
        means = {i: (sum(scores[i]) / len(scores[i]) if scores[i] else float('-inf')) for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is None:
                parent_s1 = sum(api.score(parent, 'main', 0, n)) / n
            ref = means[pidx] if pidx is not None else parent_s1
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    if not alive:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_ALIVE', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    pc = api.score(parent, 'conf', 0, g['conf_n'])
    bc = api.score(cands[best], 'conf', 0, g['conf_n'])
    d = [b - p for b, p in zip(bc, pc)]
    gain = sum(d) / g['conf_n']
    h = len(d) // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = gain > g['accept_margin'] and halves_ok
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
