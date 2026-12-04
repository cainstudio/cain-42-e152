import math
import statistics

def research(g, api):
    parent = api.parent()
    diag_n = g.get('diag_n', 0)
    diag = None
    if diag_n > 0:
        try:
            diag = api.diagnose(parent, 'diag', diag_n)
        except Exception as e:
            if 'BudgetExceeded' in str(type(e)):
                raise
            diag = None
    n_prop = max(1, int(g.get('n_prop', 4)))
    frac = g.get('frac_targeted', 0.0)
    n_t = int(round(n_prop * frac)) if diag else 0
    props = []
    if n_t > 0:
        try:
            props = list(api.targeted(diag['id'])[:n_t])
        except Exception as e:
            if 'BudgetExceeded' in str(type(e)):
                raise
            props = []
    sigma = g.get('sigma', 0.1)
    p_gene = g.get('p_gene', 0.35)
    diversity = g.get('diversity', 0.0)
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if diversity and any(api.dist(c, q) < diversity for q in props):
            continue
        props.append(c)
    preserve = bool(g.get('preserve_parent', True))
    cands = list(props) + ([parent] if preserve else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    stages = [int(g.get('s1', 10)), int(g.get('s2', 30)), int(g.get('s3', 60))]
    keep = [g.get('keep1', 0.5), g.get('keep2', 0.5)]
    early = g.get('early_abort', 0.0)
    parent_scores = None
    for k, n in enumerate(stages):
        for i in alive:
            start = len(scores[i])
            if n > start:
                scores[i] += list(api.score(cands[i], 'main', start, n))
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
        if k == 0 and early > 0:
            if pidx is not None:
                ref = means.get(pidx, float('-inf'))
            else:
                if parent_scores is None:
                    ps = api.score(parent, 'main', 0, n)
                    parent_scores = (sum(ps) / len(ps)) if ps else float('-inf')
                ref = parent_scores
            others = [v for i, v in means.items() if i != pidx]
            if others and ref != float('-inf') and max(others) < ref + early:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        if k < 2:
            nk = max(1, int(round(len(alive) * keep[k])))
        else:
            nk = 1
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        if not alive:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_ALIVE', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    n = int(g.get('conf_n', 30))
    if n < 2:
        return {'submitted': False, 'successor': None, 'outcome': 'CONF_TOO_SMALL', 'n_candidates': len(props)}
    pc = list(api.score(parent, 'conf', 0, n))
    bc = list(api.score(cands[best], 'conf', 0, n))
    m = min(len(pc), len(bc))
    if m < 2:
        return {'submitted': False, 'successor': None, 'outcome': 'CONF_SHORT', 'n_candidates': len(props)}
    pc, bc = pc[:m], bc[:m]
    gain = (sum(bc) - sum(pc)) / m
    diffs = [b - p for b, p in zip(bc, pc)]
    se = statistics.stdev(diffs) / math.sqrt(m)
    z = g.get('z_conf', 1.0)
    margin = g.get('accept_margin', 0.0)
    sub = gain > margin and gain > z * se
    return {'submitted': sub, 'successor': cands[best] if sub else None,
            'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
