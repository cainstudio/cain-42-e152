import math
import random
import statistics

def research(g, api):
    parent = api.parent()
    diag = api.diagnose(parent, 'diag', g['diag_n']) if g['diag_n'] > 0 else None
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
    scores = {i: [] for i in range(len(cands))}
    stages = (max(1, g['s1']), max(1, g['s2']), max(1, g['s3']))
    keep = (g['keep1'], g['keep2'], 0.0)
    parent_s1 = None
    for k, n in enumerate(stages):
        for i in alive:
            need = n - len(scores[i])
            if need > 0:
                scores[i] += api.score(cands[i], 'main', len(scores[i]), len(scores[i]) + need)
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is None:
                ps = api.score(parent, 'main', 0, n)
                parent_s1 = sum(ps) / len(ps) if ps else 0.0
                ref = parent_s1
                rivals = [v for i, v in means.items()]
            else:
                ref = means[pidx]
                rivals = [v for i, v in means.items() if i != pidx]
            if rivals and max(rivals) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        if k == len(stages) - 1:
            nk = 1
        else:
            nk = max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        if not alive:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_ALIVE', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    N = max(2, g['conf_n'])
    b = max(2, N // 2)
    d1 = [x - y for x, y in zip(api.score(cands[best], 'conf', 0, b), api.score(parent, 'conf', 0, b))]
    if not d1:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    m1 = sum(d1) / len(d1)
    if m1 < g['accept_margin']:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    d2 = [x - y for x, y in zip(api.score(cands[best], 'conf', b, N), api.score(parent, 'conf', b, N))]
    d = d1 + d2
    n = len(d)
    mean = sum(d) / n
    se = statistics.pstdev(d) / math.sqrt(n) if n > 1 else float('inf')
    sub = mean > g['accept_margin'] and mean - g['z'] * se > 0
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
