def _mean(xs):
    return sum(xs) / len(xs) if xs else float('-inf')

def _run(g, api):
    parent = api.parent()
    diag = None
    props = []
    if g['diag_n'] > 0 and api.budget()['left'] >= g['diag_n'] + g['s1']:
        try:
            diag = api.diagnose(parent, 'diag', g['diag_n'])
            if not isinstance(diag, dict) or 'id' not in diag:
                diag = None
        except Exception:
            diag = None
    n_t = int(round(g['n_prop'] * g['frac_targeted'])) if diag else 0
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
    stages = (max(1, g['s1']), max(1, g['s2']), max(1, g['s3']))
    keep = (g['keep1'], g['keep2'])
    for k, n in enumerate(stages):
        for i in alive:
            start = len(scores[i])
            got = api.score(cands[i], 'main', start, start + n)
            scores[i] += list(got) if got else []
        means = {i: _mean(scores[i]) for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is not None:
                ref = means[pidx]
            else:
                rs = list(api.score(parent, 'main', 0, n) or [])
                ref = _mean(rs)
            others = [v for i, v in means.items() if i != pidx]
            if others and ref != float('-inf') and max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == len(stages) - 1 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    try:
        m = max(1, g['conf_n'])
        pc = list(api.score(parent, 'conf', 0, m))
        bc = list(api.score(cands[best], 'conf', 0, m))
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET', 'n_candidates': len(props)}
    L = min(len(pc), len(bc))
    if L == 0:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    d = [bc[j] - pc[j] for j in range(L)]
    gain = sum(d) / L
    h = L // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = gain > g['accept_margin'] and halves_ok
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}

def research(g, api):
    try:
        return _run(g, api)
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'GUARDED_ABORT', 'n_candidates': 0}
