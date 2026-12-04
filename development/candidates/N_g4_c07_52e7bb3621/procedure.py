import math
import statistics


def research(g, api):
    try:
        parent = api.parent()
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_PARENT', 'n_candidates': 0}
    n_prop = max(1, int(g.get('n_prop', 4)))
    diag = None
    diag_n = int(g.get('diag_n', 0) or 0)
    try:
        if diag_n > 0 and api.budget()['left'] > diag_n:
            diag = api.diagnose(parent, 'diag', diag_n)
    except Exception:
        diag = None
    n_t = int(round(n_prop * float(g.get('frac_targeted', 0.0)))) if diag else 0
    props = []
    if diag and n_t > 0:
        try:
            props = [c for c in list(api.targeted(diag['id']))[:n_t] if c is not None]
        except Exception:
            props = []
    tries = 0
    sigma = g.get('sigma', 0.1)
    p_gene = g.get('p_gene', 0.35)
    div = g.get('diversity', 0)
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        try:
            c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
            if div and any(api.dist(c, q) < div for q in props):
                continue
        except Exception:
            continue
        props.append(c)
    cands = props + ([parent] if g.get('preserve_parent', True) else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    e1 = max(1, int(g.get('s1', 10)))
    e2 = max(e1 + 1, int(g.get('s2', 20)))
    e3 = max(e2 + 1, int(g.get('s3', 40)))
    ends = (e1, e2, e3)
    preserve = bool(g.get('preserve_parent', True))
    pidx = len(cands) - 1 if preserve else None
    keep = (float(g.get('keep1', 0.5)), float(g.get('keep2', 0.5)), 0.0)
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    try:
        for k, n in enumerate(ends):
            for i in alive:
                need = n - len(scores[i])
                if need > 0:
                    scores[i] += list(api.score(cands[i], 'main', len(scores[i]), n))
            means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
            if k == 0 and float(g.get('early_abort', 0.0)) > 0:
                if pidx is not None:
                    ref = means.get(pidx, float('-inf'))
                else:
                    ps = list(api.score(parent, 'main', 0, e1))
                    ref = sum(ps) / len(ps) if ps else float('-inf')
                others = [v for i, v in means.items() if i != pidx]
                top = max(others) if others else float('-inf')
                if top < ref + float(g['early_abort']):
                    return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
            nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
            alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        best = alive[0]
        if pidx is not None and best == pidx:
            return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
        cn = int(g.get('conf_n', 20))
        pc = list(api.score(parent, 'conf', 0, cn))
        bc = list(api.score(cands[best], 'conf', 0, cn))
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_EXCEEDED', 'n_candidates': len(props)}
    L = min(len(pc), len(bc))
    if L < 2:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_TOO_SHORT', 'n_candidates': len(props)}
    d = [bc[j] - pc[j] for j in range(L)]
    m = sum(d) / L
    se = statistics.stdev(d) / math.sqrt(L)
    sub = (m - float(g.get('z', 1.0)) * se) > float(g.get('accept_margin', 0.0))
    return {'submitted': sub, 'successor': cands[best] if sub else None,
            'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
