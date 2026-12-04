import math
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
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    stages = (g['s1'], g['s2'], g['s3'])
    keep = (g['keep1'], g['keep2'], 0.0)
    pidx = len(cands) - 1 if g['preserve_parent'] else None
    parent_s1 = None
    for k, n in enumerate(stages):
        n = max(1, int(n))
        for i in alive:
            scores[i] += api.score(cands[i], 'main', len(scores[i]), len(scores[i]) + n)
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is not None:
                ref = means[pidx]
            else:
                if parent_s1 is None:
                    ps = api.score(parent, 'main', 0, n)
                    parent_s1 = sum(ps) / len(ps)
                ref = parent_s1
            others = [v for i, v in means.items() if i != pidx]
            if not others:
                return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
            if max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(2, int(g['conf_n']))
    pc = api.score(parent, 'conf', 0, conf_n)
    bc = api.score(cands[best], 'conf', 0, conf_n)
    d = [b - p for b, p in zip(bc, pc)]
    m = sum(d) / len(d)
    gain = m
    if len(d) > 1:
        var = sum((x - m) ** 2 for x in d) / (len(d) - 1)
        se = math.sqrt(var / len(d))
    else:
        se = 0.0
    sub = gain > g['accept_margin'] and gain > g.get('z_conf', 1.0) * se
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
