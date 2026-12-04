def research(g, api):
    parent = api.parent()
    props = []
    diag = None
    if g['diag_n'] > 0:
        try:
            diag = api.diagnose(parent, 'diag', g['diag_n'])
            n_t = int(round(g['n_prop'] * g['frac_targeted']))
            props = list(api.targeted(diag['id'])[:n_t]) if n_t else []
        except Exception as e:
            if 'BudgetExceeded' in str(type(e)):
                raise
            diag, props = None, []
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
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    stages = (max(1, int(g['s1'])), max(1, int(g['s2'])), max(1, int(g['s3'])))
    keep = (g['keep1'], g['keep2'])
    pidx = len(cands) - 1 if g['preserve_parent'] else None
    for k, n in enumerate(stages):
        for i in alive:
            s = len(scores[i])
            scores[i] += api.score(cands[i], 'main', s, s + n)
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is not None:
                ref = means[pidx]
            else:
                ps = api.score(parent, 'main', 0, n)
                ref = sum(ps) / max(1, len(ps))
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = max(1, int(round(len(alive) * keep[k]))) if k < 2 else 1
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    cn = max(2, int(g['conf_n']))
    pc = api.score(parent, 'conf', 0, cn)
    bc = api.score(cands[best], 'conf', 0, cn)
    d = [b - p for b, p in zip(bc, pc)]
    if not d:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_EMPTY', 'n_candidates': len(props)}
    gain = sum(d) / len(d)
    h = len(d) // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = gain > g['accept_margin'] and halves_ok
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
