import math
import statistics

def research(g, api):
    parent = api.parent()
    diag = None
    if g['diag_n'] > 0 and api.budget()['left'] >= g['diag_n']:
        diag = api.diagnose(parent, 'diag', g['diag_n'])
    n_t = int(round(g['n_prop'] * g['frac_targeted'])) if diag else 0
    props = []
    if n_t:
        try:
            props = list(api.targeted(diag['id']))[:n_t]
        except Exception:
            props = []
    n_prop = max(1, int(g['n_prop']))
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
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
    keep = (g['keep1'], g['keep2'], 0.0)
    pidx = len(cands) - 1 if g['preserve_parent'] else None
    parent_s1 = None
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], 'main', len(scores[i]), len(scores[i]) + n)
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is None:
                parent_s1 = sum(api.score(parent, 'main', 0, n)) / n
                ref = parent_s1
                others = [means[i] for i in alive]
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
    n = max(1, int(g['conf_n']))
    pc = api.score(parent, 'conf', 0, n)
    bc = api.score(cands[best], 'conf', 0, n)
    m = min(len(pc), len(bc))
    if m == 0:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    pc, bc = pc[:m], bc[:m]
    gain = (sum(bc) - sum(pc)) / m
    d = [b - p for b, p in zip(bc, pc)]
    se = (statistics.stdev(d) / math.sqrt(len(d))) if len(d) > 1 else 0.0
    sub = gain > g['accept_margin'] + g.get('z_conf', 1.0) * se
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
