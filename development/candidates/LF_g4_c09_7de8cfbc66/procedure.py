import math, statistics
def research(g, api):
    parent = api.parent()
    diag = None
    if g['diag_n'] > 0:
        diag = api.diagnose(parent, 'diag', g['diag_n'])
    n_t = int(round(g['n_prop'] * g['frac_targeted'])) if diag else 0
    props = list(api.targeted(diag['id'])[:n_t]) if n_t else []
    tries = 0
    while len(props) < g['n_prop'] and tries < 20 * g['n_prop']:
        tries += 1
        c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        if g['diversity'] and any(api.dist(c, q) < g['diversity'] for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if g['preserve_parent'] else [])
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    stages = (g['s1'], g['s2'], g['s3'])
    keep = (g['keep1'], g['keep2'], 0.0)
    pidx = len(cands) - 1 if g['preserve_parent'] else None
    parent_s1 = None
    for k, n in enumerate(stages):
        if n <= 0:
            continue
        for i in alive:
            start = len(scores[i])
            scores[i] += list(api.score(cands[i], 'main', start, start + n))
        means = {i: (sum(scores[i]) / len(scores[i]) if scores[i] else -1e18) for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is None:
                parent_s1 = sum(api.score(parent, 'main', 0, n)) / n
                ref = parent_s1
            else:
                ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    pc = list(api.score(parent, 'conf', 0, g['conf_n']))
    bc = list(api.score(cands[best], 'conf', 0, g['conf_n']))
    extra = min(g['conf_extra'], api.budget()['left'] // 4)
    if extra > 0:
        pc = pc + list(api.score(parent, 'conf', g['conf_n'], g['conf_n'] + extra))
        bc = bc + list(api.score(cands[best], 'conf', g['conf_n'], g['conf_n'] + extra))
    d = [b - p for b, p in zip(bc, pc)]
    n = len(d)
    if n == 0:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    gain = sum(d) / n
    sd = statistics.stdev(d) if n > 1 else 0.0
    lcb = gain - g['z'] * sd / math.sqrt(n)
    h = n // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = lcb > g['accept_margin'] and halves_ok
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
