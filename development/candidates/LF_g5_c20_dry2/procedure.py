def research(g, api):
    parent = api.parent()
    n_prop = max(1, int(g['n_prop']))
    diag = None
    try:
        if int(g['diag_n']) > 0:
            diag = api.diagnose(parent, 'diag', int(g['diag_n']))
    except Exception:
        diag = None
    n_t = int(round(n_prop * g['frac_targeted'])) if diag else 0
    props = []
    if n_t > 0:
        try:
            props = list(api.targeted(diag['id']) or [])[:n_t]
        except Exception:
            props = []
    tries = 0
    thr = g['diversity']
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        if thr and (api.dist(c, parent) < 0.5 * thr or any(api.dist(c, q) < thr for q in props)):
            if tries % n_prop == 0:
                thr = thr * 0.8
            continue
        props.append(c)
    if not props:
        props.append(api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene']))
    cands = props + ([parent] if g['preserve_parent'] else [])
    pidx = len(cands) - 1 if g['preserve_parent'] else None
    scores = {i: [] for i in range(len(cands))}
    alive = list(range(len(cands)))
    ends = []
    cum = 0
    for n in (g['s1'], g['s2'], g['s3']):
        cum = max(cum, int(n), 1)
        ends.append(cum)
    keep = (g['keep1'], g['keep2'])
    parent_scores = None
    def _sc(cfg, pool, a, b):
        try:
            r = api.score(cfg, pool, a, b)
            return list(r) if r is not None else []
        except Exception:
            return None
    for k, end in enumerate(ends):
        for i in alive:
            have = len(scores[i])
            if have < end:
                got = _sc(cands[i], 'main', have, end)
                if got is None:
                    return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_OR_ERROR', 'n_candidates': len(props)}
                scores[i] += got
        means = {i: (sum(scores[i]) / len(scores[i]) if scores[i] else float('-inf')) for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is not None:
                ref = means[pidx]
            else:
                parent_scores = _sc(parent, 'main', 0, end)
                if parent_scores is None:
                    return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_OR_ERROR', 'n_candidates': len(props)}
                ref = sum(parent_scores) / max(1, len(parent_scores))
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
    conf_n = max(2, int(g['conf_n']))
    pc = _sc(parent, 'conf', 0, conf_n)
    bc = _sc(cands[best], 'conf', 0, conf_n)
    if pc is None or bc is None:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_OR_ERROR', 'n_candidates': len(props)}
    m = min(len(pc), len(bc))
    if m == 0:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    d = [bc[j] - pc[j] for j in range(m)]
    gain = sum(d) / m
    h = m // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = gain > g['accept_margin'] and halves_ok
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
