def research(g, api):
    parent = api.parent()
    diag = None
    if g['diag_n'] > 0:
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
    ends, prev = [], 0
    for n in (g['s1'], g['s2'], g['s3']):
        e = max(prev + 1, int(n))
        ends.append(e)
        prev = e
    keep = (g['keep1'], g['keep2'])
    parent_s1 = None
    for k, e in enumerate(ends):
        for i in alive:
            scores[i] += list(api.score(cands[i], 'main', len(scores[i]), e))
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is None:
                ps = list(api.score(parent, 'main', 0, e))
                parent_s1 = sum(ps) / len(ps) if ps else 0.0
                ref = parent_s1
            else:
                ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            if not others or max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        if k < 2:
            nk = max(1, int(round(len(alive) * keep[k])))
        else:
            nk = max(1, min(len(alive), int(g['final_keep'])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    left = api.budget()['left']
    if left < 2 * g['conf_n']:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_BUDGET_CONFIRM', 'n_candidates': len(props)}
    extra = max(0, min(g['conf_extra'], (left - 2 * g['conf_n']) // 2))
    m = max(1, g['conf_n'] + extra)
    try:
        pc = list(api.score(parent, 'conf', 0, m))
        bc = list(api.score(cands[best], 'conf', 0, m))
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_BUDGET_CONFIRM', 'n_candidates': len(props)}
    d = [b - p for b, p in zip(bc, pc)]
    if not d:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    gain = sum(d) / len(d)
    h = len(d) // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = gain > g['accept_margin'] and halves_ok
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
