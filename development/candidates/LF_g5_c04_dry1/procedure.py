import math

def research(g, api):
    parent = api.parent()
    preserve = bool(g.get('preserve_parent', True))
    n_prop = max(1, int(g.get('n_prop', 8)))
    sigma = float(g.get('sigma', 0.1))
    p_gene = float(g.get('p_gene', 0.35))
    div = float(g.get('diversity', 0.0))
    diag = None
    if int(g.get('diag_n', 0)) > 0:
        diag = api.diagnose(parent, 'diag', int(g['diag_n']))
    n_t = int(round(n_prop * float(g.get('frac_targeted', 0.0)))) if diag else 0
    props = list(api.targeted(diag['id'])[:n_t]) if n_t else []
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if div and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if preserve else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (int(g.get('s1', 4)), int(g.get('s2', 8)), int(g.get('s3', 16)))
    keep = (float(g.get('keep1', 0.5)), float(g.get('keep2', 0.5)))
    for k, n in enumerate(stages):
        n = max(1, n)
        for i in alive:
            scores[i] += api.score(cands[i], 'main', len(scores[i]), len(scores[i]) + n)
        means = {i: (sum(scores[i]) / len(scores[i]) if scores[i] else float('-inf')) for i in alive}
        if k == 0 and float(g.get('early_abort', 0.0)) > 0 and pidx is not None:
            ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + float(g['early_abort']):
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(2, int(g.get('conf_n', 8)))
    pc = api.score(parent, 'conf', 0, conf_n)
    bc = api.score(cands[best], 'conf', 0, conf_n)
    d = [b - p for b, p in zip(bc, pc)]
    m = len(d)
    gain = sum(d) / m if m else 0.0
    h = m // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    if m > 1:
        var = sum((x - gain) ** 2 for x in d) / (m - 1)
        se = math.sqrt(var / m)
        t = gain / se if se > 0 else (float('inf') if gain > 0 else 0.0)
    else:
        t = 0.0
    t_min = float(g.get('t_min', 2.0))
    sub = gain > float(g.get('accept_margin', 0.0)) and halves_ok and t > t_min
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
