def research(g, api):
    parent = api.parent()
    diag = None
    if g.get('diag_n', 0) > 0:
        try:
            diag = api.diagnose(parent, 'diag', g['diag_n'])
        except Exception:
            diag = None
    n_prop = int(g['n_prop'])
    n_t = int(round(n_prop * g['frac_targeted'])) if (diag and isinstance(diag, dict) and 'id' in diag) else 0
    props = []
    if n_t > 0:
        try:
            props = list(api.targeted(diag['id']) or [])[:n_t]
        except Exception:
            props = []
    tries = 0
    while len(props) < n_prop and tries < 20 * max(1, n_prop):
        tries += 1
        try:
            c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        except Exception:
            continue
        if g.get('diversity', 0) and any(api.dist(c, q) < g['diversity'] for q in props):
            continue
        props.append(c)
    cands = list(props) + ([parent] if g.get('preserve_parent') else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if g.get('preserve_parent') else None
    scores = {i: [] for i in range(len(cands))}
    alive = list(range(len(cands)))
    targets = []
    acc = 0
    for s in (g['s1'], g['s2'], g['s3']):
        acc += int(s)
        targets.append(acc)
    keep = (g['keep1'], g['keep2'])
    for k, end in enumerate(targets):
        for i in alive:
            have = len(scores[i])
            if end > have:
                try:
                    got = list(api.score(cands[i], 'main', have, end))
                except Exception:
                    got = []
                scores[i] += got
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive if scores[i]}
        alive = [i for i in alive if i in means]
        if not alive:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_SCORES', 'n_candidates': len(props)}
        if k == 0 and g.get('early_abort', 0) > 0:
            if pidx is not None and pidx in means:
                ref = means[pidx]
            else:
                try:
                    ps = list(api.score(parent, 'main', 0, end))
                except Exception:
                    ps = []
                ref = sum(ps) / len(ps) if ps else 0.0
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        if k == 2:
            nk = 1
        else:
            nk = max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, int(g.get('conf_n', 1)))
    try:
        pc = list(api.score(parent, 'conf', 0, conf_n))
        bc = list(api.score(cands[best], 'conf', 0, conf_n))
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'CONF_FAILED', 'n_candidates': len(props)}
    denom = max(1, min(len(pc), len(bc)))
    if denom == 0 or not pc or not bc:
        return {'submitted': False, 'successor': None, 'outcome': 'CONF_EMPTY', 'n_candidates': len(props)}
    gain = (sum(bc[:denom]) - sum(pc[:denom])) / denom
    sub = gain > g.get('accept_margin', 0.0)
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
