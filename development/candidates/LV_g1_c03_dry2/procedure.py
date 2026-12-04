import math, statistics
def research(g, api):
    parent = api.parent()
    diag = None
    if g.get('diag_n', 0) > 0:
        diag = api.diagnose(parent, 'diag', g['diag_n'])
    n_t = int(round(g['n_prop'] * g['frac_targeted'])) if diag else 0
    props = []
    if diag and n_t > 0:
        props = list(api.targeted(diag['id'])[:n_t])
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
    for k, n in enumerate(stages):
        n = int(n)
        if n <= 0:
            return {'submitted': False, 'successor': None, 'outcome': 'BAD_STAGE_SIZE', 'n_candidates': len(props)}
        for i in alive:
            got = api.score(cands[i], 'main', len(scores[i]), len(scores[i]) + n)
            scores[i] += list(got)
        means = {}
        for i in alive:
            means[i] = (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf')
        if k == 0 and g['early_abort'] > 0:
            if pidx is None:
                ref_s = api.score(parent, 'main', 0, n)
                ref = (sum(ref_s) / len(ref_s)) if ref_s else float('-inf')
            else:
                ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            if not others or max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    n = int(g['conf_n'])
    if n < 2:
        return {'submitted': False, 'successor': None, 'outcome': 'CONF_TOO_SMALL', 'n_candidates': len(props)}
    pc = list(api.score(parent, 'conf', 0, n))
    bc = list(api.score(cands[best], 'conf', 0, n))
    m_len = min(len(pc), len(bc))
    d = [bc[j] - pc[j] for j in range(m_len)]
    if len(d) < 2:
        return {'submitted': False, 'successor': None, 'outcome': 'CONF_INSUFFICIENT', 'n_candidates': len(props)}
    m = sum(d) / len(d)
    se = statistics.stdev(d) / math.sqrt(len(d))
    sub = (m - g['lcb_z'] * se) > g['accept_margin']
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
