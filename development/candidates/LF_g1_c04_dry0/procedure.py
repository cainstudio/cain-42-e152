import math
import statistics

def research(g, api):
    parent = api.parent()
    diag = None
    if g['diag_n'] > 0:
        diag = api.diagnose(parent, 'diag', g['diag_n'])
    n_t = int(round(g['n_prop'] * g['frac_targeted'])) if diag else 0
    props = api.targeted(diag['id'])[:n_t] if n_t else []
    tries = 0
    while len(props) < g['n_prop'] and tries < 20 * g['n_prop']:
        tries += 1
        c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        if g['diversity'] and any(api.dist(c, q) < g['diversity'] for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if g['preserve_parent'] else [])
    alive, scores = list(range(len(cands))), {i: [] for i in range(len(cands))}
    stages, keep = (g['s1'], g['s2'], g['s3']), (g['keep1'], g['keep2'], 0.0)
    pidx = len(cands) - 1 if g['preserve_parent'] else None
    parent_s1 = None
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], 'main', len(scores[i]), n)
        means = {i: sum(scores[i]) / n for i in alive}
        if k == 0 and g['early_abort'] > 0:
            parent_s1 = parent_s1 if pidx is not None else sum(api.score(parent, 'main', 0, n)) / n
            ref = means[pidx] if pidx is not None else parent_s1
            if max(v for i, v in means.items() if i != pidx) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    reg_n = g.get('reg_n', 0)
    left = api.budget()['left']
    if left < 2 * g['conf_n'] + 2 * reg_n:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_SHORT', 'n_candidates': len(props)}
    pc = api.score(parent, 'conf', 0, g['conf_n'])
    bc = api.score(cands[best], 'conf', 0, g['conf_n'])
    d = [b - p for b, p in zip(bc, pc)]
    n_c = len(d)
    gain = sum(d) / n_c
    sd = statistics.pstdev(d) if n_c > 1 else 0.0
    lcb = gain - g.get('lcb_k', 0.0) * sd / math.sqrt(n_c)
    regressed = False
    if reg_n > 0:
        pr = api.score(parent, 'diag', 0, reg_n)
        br = api.score(cands[best], 'diag', 0, reg_n)
        reg = (sum(br) - sum(pr)) / reg_n
        regressed = reg < -g.get('reg_tol', 0.0)
    sub = lcb > g['accept_margin'] and not regressed
    outcome = 'SUBMITTED' if sub else ('REGRESSION_REJECTED' if regressed else 'CONFIRMATION_REJECTED')
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': outcome, 'n_candidates': len(props)}
