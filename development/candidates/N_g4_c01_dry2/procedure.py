def research(g, api):
    def _is_budget(e):
        return 'BudgetExceeded' in str(type(e))
    parent = api.parent()
    diag = None
    props = []
    if g['diag_n'] > 0:
        try:
            diag = api.diagnose(parent, 'diag', g['diag_n'])
        except Exception as e:
            if _is_budget(e):
                raise
            diag = None
    if diag:
        n_t = int(round(g['n_prop'] * g['frac_targeted']))
        try:
            props = list(api.targeted(diag['id'])[:n_t]) if n_t else []
        except Exception as e:
            if _is_budget(e):
                raise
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
    keep = (g['keep1'], g['keep2'], 0.0)
    parent_s1 = None
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += list(api.score(cands[i], 'main', len(scores[i]), len(scores[i]) + n))
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive if scores[i]}
        if k == 0 and g['early_abort'] > 0:
            if pidx is not None:
                ref = means.get(pidx, float('-inf'))
            else:
                parent_s1 = sum(api.score(parent, 'main', 0, n)) / n
                ref = parent_s1
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means.get(i, float('-inf')), i))[:nk]
        if not alive:
            break
    if not alive:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_SURVIVOR', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    pc = api.score(parent, 'conf', 0, g['conf_n'])
    bc = api.score(cands[best], 'conf', 0, g['conf_n'])
    gain = (sum(bc) - sum(pc)) / g['conf_n']
    sub = gain > g['accept_margin']
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
