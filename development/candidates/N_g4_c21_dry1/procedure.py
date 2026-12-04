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
        s = g['sigma'] * (0.5 if tries % 2 else 1.0)
        c = api.jitter(parent, s, genes=True, p_gene=g['p_gene'])
        if g['diversity'] and (api.dist(c, parent) < g['diversity'] or any(api.dist(c, q) < g['diversity'] for q in props)):
            continue
        props.append(c)
    cands = props + ([parent] if g['preserve_parent'] else [])
    if not cands:
        cands = [parent]
    pidx = len(cands) - 1 if (g['preserve_parent'] or not props) else None
    n_c = len(cands)
    alive = list(range(n_c))
    scores = {i: [] for i in range(n_c)}
    stages = (max(1, g['s1']), max(1, g['s2']), max(1, g['s3']))
    keep = (g['keep1'], g['keep2'], 0.0)
    parent_s1 = None
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], 'main', len(scores[i]), n)
        means = {i: sum(scores[i]) / max(1, len(scores[i])) for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is None:
                if parent_s1 is None:
                    parent_s1 = sum(api.score(parent, 'main', 0, n)) / max(1, n)
                ref = parent_s1
            else:
                ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            best_other = max(others) if others else float('-inf')
            if best_other < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, g['conf_n'])
    pc = api.score(parent, 'conf', 0, conf_n)
    bc = api.score(cands[best], 'conf', 0, conf_n)
    gain = (sum(bc) - sum(pc)) / conf_n
    sub = gain > g['accept_margin']
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
