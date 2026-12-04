def research(g, api):
    D = {'diag_n': 0, 'n_prop': 8, 'frac_targeted': 0.5, 'sigma': 0.1, 'p_gene': 0.35, 'diversity': 0.0, 'preserve_parent': 1, 's1': 50, 's2': 100, 's3': 100, 'keep1': 0.5, 'keep2': 0.5, 'early_abort': 0.0, 'conf_n': 100, 'accept_margin': 0.0}
    G = lambda k: g[k] if k in g else D[k]
    parent = api.parent()
    diag = None
    if G('diag_n') > 0:
        try:
            diag = api.diagnose(parent, 'diag', int(G('diag_n')))
        except Exception as e:
            if 'Budget' in str(e):
                raise
            diag = None
    n_prop = int(G('n_prop'))
    n_t = int(round(n_prop * G('frac_targeted'))) if diag else 0
    props = []
    if n_t:
        try:
            props = list(api.targeted(diag['id'])[:n_t])
        except Exception as e:
            if 'Budget' in str(e):
                raise
            props = []
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, G('sigma'), genes=True, p_gene=G('p_gene'))
        if G('diversity') and any(api.dist(c, q) < G('diversity') for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if G('preserve_parent') else [])
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    stages = (int(G('s1')), int(G('s2')), int(G('s3')))
    keep = (G('keep1'), G('keep2'), 0.0)
    pidx = len(cands) - 1 if G('preserve_parent') else None
    parent_s1 = None
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], 'main', len(scores[i]), n)
        means = {i: sum(scores[i]) / n for i in alive}
        if k == 0 and G('early_abort') > 0:
            parent_s1 = parent_s1 if pidx is not None else sum(api.score(parent, 'main', 0, n)) / n
            ref = means[pidx] if pidx is not None else parent_s1
            if max(v for i, v in means.items() if i != pidx) < ref + G('early_abort'):
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    pc = api.score(parent, 'conf', 0, int(G('conf_n')))
    bc = api.score(cands[best], 'conf', 0, int(G('conf_n')))
    gain = (sum(bc) - sum(pc)) / G('conf_n')
    sub = gain > G('accept_margin')
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
