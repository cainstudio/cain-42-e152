import math
import random
import statistics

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
    m = len(cands)
    alive = list(range(m))
    scores = {i: [] for i in range(m)}
    stages = (g['s1'], g['s2'], g['s3'])
    keep = (g['keep1'], g['keep2'], 0.0)
    pidx = m - 1 if g['preserve_parent'] else None
    parent_s1 = None
    cum = 0
    for k, n in enumerate(stages):
        end = cum + n
        for i in alive:
            have = len(scores[i])
            if end > have:
                scores[i] += api.score(cands[i], 'main', have, end)
        cum = end
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is None:
                parent_s1 = sum(api.score(parent, 'main', 0, end)) / end
                ref = parent_s1
                challengers = list(alive)
            else:
                ref = means[pidx]
                challengers = [i for i in alive if i != pidx]
            if not challengers or max(means[i] for i in challengers) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    s = g['conf_n']
    pc = api.score(parent, 'conf', 0, s)
    bc = api.score(cands[best], 'conf', 0, s)
    d = [b - p for b, p in zip(bc, pc)]
    def lcb(xs):
        n = len(xs)
        mu = sum(xs) / n
        se = statistics.stdev(xs) / math.sqrt(n) if n > 1 else 0.0
        return mu, mu - g.get('z', 0.0) * se
    gain, low = lcb(d)
    ext = g.get('ext_n', 0)
    reserve = g.get('reserve', 0)
    if ext and gain > g['accept_margin'] and low <= g['accept_margin'] and api.budget()['left'] > 2 * ext + reserve:
        pc2 = api.score(parent, 'conf', s, s + ext)
        bc2 = api.score(cands[best], 'conf', s, s + ext)
        d += [b - p for b, p in zip(bc2, pc2)]
        gain, low = lcb(d)
    sub = low > g['accept_margin']
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
