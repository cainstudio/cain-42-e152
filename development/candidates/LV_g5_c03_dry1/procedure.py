def research(g, api):
    parent = api.parent()
    diag = None
    if g['diag_n'] > 0:
        try:
            diag = api.diagnose(parent, 'diag', g['diag_n'])
        except Exception:
            diag = None
    n_prop = max(1, int(g['n_prop']))
    n_t = int(round(n_prop * g['frac_targeted'])) if diag else 0
    props = []
    if n_t > 0:
        try:
            props = list(api.targeted(diag['id']))[:n_t]
        except Exception:
            props = []
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        if g['diversity'] and any(api.dist(c, q) < g['diversity'] for q in props):
            continue
        props.append(c)
    cands = list(props)
    pidx = None
    if g['preserve_parent']:
        pidx = len(cands)
        cands.append(parent)
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = [max(1, int(g['s1'])), max(1, int(g['s2'])), max(1, int(g['s3']))]
    keep = [g['keep1'], g['keep2']]
    for k, n in enumerate(stages):
        for i in alive:
            have = len(scores[i])
            if n > have:
                scores[i] += list(api.score(cands[i], 'main', have, n))
        means = {i: sum(scores[i][:n]) / float(n) for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is not None:
                ref = means[pidx]
            else:
                ref = sum(api.score(parent, 'main', 0, n)) / float(n)
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        if k < 2:
            nk = max(1, int(round(len(alive) * keep[k])))
        else:
            nk = 1
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, int(g['conf_n']))
    pc = list(api.score(parent, 'conf', 0, conf_n))
    bc = list(api.score(cands[best], 'conf', 0, conf_n))
    gain = (sum(bc) - sum(pc)) / float(conf_n)
    sub = gain > g['accept_margin']
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
