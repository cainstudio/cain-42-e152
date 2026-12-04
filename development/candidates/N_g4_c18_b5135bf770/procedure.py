def research(g, api):
    parent = api.parent()
    diag = None
    dn = g.get('diag_n', 0)
    if dn > 0:
        try:
            diag = api.diagnose(parent, 'diag', dn)
        except Exception as e:
            if 'BudgetExceeded' in str(type(e)):
                raise
            diag = None
    n_prop = int(g.get('n_prop', 8))
    frac = g.get('frac_targeted', 0.0)
    n_t = int(round(n_prop * frac)) if diag else 0
    props = []
    if n_t and diag and 'id' in diag:
        try:
            cand = api.targeted(diag['id'])
            props = list(cand)[:n_t] if cand else []
        except Exception as e:
            if 'BudgetExceeded' in str(type(e)):
                raise
            props = []
    sigma = g.get('sigma', 0.1)
    p_gene = g.get('p_gene', 0.35)
    div = g.get('diversity', 0.0)
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if div and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    preserve = g.get('preserve_parent', True)
    cands = props + ([parent] if preserve else [])
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    stages = (g['s1'], g['s2'], g['s3'])
    keep = (g['keep1'], g['keep2'], 0.0)
    pidx = len(cands) - 1 if preserve else None
    parent_s1 = None
    early = g.get('early_abort', 0.0)
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], 'main', len(scores[i]), n)
        means = {i: sum(scores[i]) / n for i in alive}
        if k == 0 and early > 0:
            if pidx is None:
                parent_s1 = sum(api.score(parent, 'main', 0, n)) / n
                ref = parent_s1
            else:
                ref = means[pidx]
            if max(v for i, v in means.items() if i != pidx) < ref + early:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = g['conf_n']
    pc = api.score(parent, 'conf', 0, conf_n)
    bc = api.score(cands[best], 'conf', 0, conf_n)
    gain = (sum(bc) - sum(pc)) / conf_n
    sub = gain > g['accept_margin']
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
