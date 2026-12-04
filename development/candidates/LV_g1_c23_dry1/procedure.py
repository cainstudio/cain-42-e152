import math
import statistics

def research(g, api):
    parent = api.parent()
    diag = api.diagnose(parent, 'diag', g['diag_n']) if g['diag_n'] > 0 else None
    n_t = int(round(g['n_prop'] * g['frac_targeted'])) if diag else 0
    props = api.targeted(diag['id'])[:n_t] if n_t else []
    tries = 0
    while len(props) < g['n_prop'] and tries < 20 * g['n_prop']:
        tries += 1
        c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        if g['diversity'] and any(api.dist(c, q) < g['diversity'] for q in props):
            continue
        props.append(c)
    cands = props + [parent]
    pidx = len(cands) - 1
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (g['s1'], g['s2'], g['s3'])
    keep = (g['keep1'], g['keep2'])
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], 'main', len(scores[i]), n)
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive}
        if k == 0 and g['early_abort'] > 0:
            ref = means[pidx]
            if max(v for i, v in means.items() if i != pidx) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        others = sorted([i for i in alive if i != pidx], key=lambda i: (-means[i], i))
        nk = 1 if k == 2 else max(1, int(round(len(others) * keep[k])))
        alive = others[:nk] + [pidx]
    def paired_mean(i):
        d = [a - b for a, b in zip(scores[i], scores[pidx])]
        return sum(d) / len(d)
    others = [i for i in alive if i != pidx]
    if not others:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    best = max(others, key=lambda i: (paired_mean(i), -i))
    if paired_mean(best) <= 0:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    n_c = g['conf_n']
    try:
        bc = api.score(cands[best], 'conf', 0, n_c)
        pc = api.score(parent, 'conf', 0, n_c)
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_STOP', 'n_candidates': len(props)}
    d = [a - b for a, b in zip(bc, pc)]
    m = sum(d) / len(d)
    sd = statistics.stdev(d) if len(d) > 1 else 0.0
    se = sd / math.sqrt(len(d)) if sd > 0 else 1e-12
    z = g.get('z', 2.0)
    sub = m > g['accept_margin'] and m / se > z
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
