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
    scores = {i: [] for i in range(len(cands))}
    alive = list(range(len(cands)))
    stages = (g['s1'], g['s2'], g['s3'])
    keep = (g['keep1'], g['keep2'])
    means = {}
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], 'main', len(scores[i]), n)
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if max(v for i, v in means.items() if i != pidx) < means[pidx] + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        if k < 2:
            nk = max(1, int(round(len(alive) * keep[k])))
            top = sorted([i for i in alive if i != pidx], key=lambda i: (-means[i], i))[:nk]
            alive = top + [pidx]
    chall = [i for i in alive if i != pidx]
    best = max(chall, key=lambda i: (means[i], -i))
    if means[best] - means[pidx] <= g.get('screen_margin', 0.0):
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    pc = api.score(parent, 'conf', 0, g['conf_n'])
    bc = api.score(cands[best], 'conf', 0, g['conf_n'])
    d = [b - p for b, p in zip(bc, pc)]
    gain = sum(d) / g['conf_n']
    h = len(d) // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = gain > g['accept_margin'] and halves_ok
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
