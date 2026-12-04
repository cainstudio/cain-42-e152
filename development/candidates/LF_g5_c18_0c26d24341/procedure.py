def research(g, api):
    parent = api.parent()
    n_prop = max(1, int(g.get('n_prop', 4)))
    diag = None
    if g.get('diag_n', 0) > 0:
        diag = api.diagnose(parent, 'diag', g['diag_n'])
    n_t = int(round(n_prop * g.get('frac_targeted', 0.0))) if diag else 0
    props = list(api.targeted(diag['id'])[:n_t]) if n_t else []
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, g.get('sigma', 0.1), genes=True, p_gene=g.get('p_gene', 0.35))
        div = g.get('diversity', 0)
        if div and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if g.get('preserve_parent', True) else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    stages = (max(1, g.get('s1', 10)), max(1, g.get('s2', 30)), max(1, g.get('s3', 60)))
    keep = (g.get('keep1', 0.5), g.get('keep2', 0.5), 0.0)
    pidx = len(cands) - 1 if g.get('preserve_parent', True) else None
    parent_s1 = None
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], 'main', len(scores[i]), len(scores[i]) + n)
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
        if k == 0 and g.get('early_abort', 0) > 0:
            if pidx is None:
                parent_s1 = sum(api.score(parent, 'main', 0, n)) / n
                ref = parent_s1
            else:
                ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            if not others or max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        if k == 2:
            nk = 1
        else:
            nk = max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    if not alive:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_SURVIVOR', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(2, int(g.get('conf_n', 30)))
    margin = g.get('accept_margin', 0.0)
    z = g.get('z', 1.645)
    pc = api.score(parent, 'conf', 0, conf_n)
    bc = api.score(cands[best], 'conf', 0, conf_n)
    d = [b - p for b, p in zip(bc, pc)]
    while True:
        n = len(d)
        m = sum(d) / n
        var = sum((x - m) ** 2 for x in d) / max(1, n - 1)
        se = math.sqrt(var / n)
        lcb = m - z * se
        if lcb > margin or n >= 2 * conf_n:
            break
        chunk = min(max(1, conf_n // 2), 2 * conf_n - n)
        try:
            pc2 = api.score(parent, 'conf', n, n + chunk)
            bc2 = api.score(cands[best], 'conf', n, n + chunk)
        except Exception:
            break
        if not pc2 or not bc2:
            break
        d += [b - p for b, p in zip(bc2, pc2)]
    n = len(d)
    gain = sum(d) / n
    m = gain
    var = sum((x - m) ** 2 for x in d) / max(1, n - 1)
    lcb = m - z * math.sqrt(var / n)
    h = n // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = gain > margin and halves_ok and lcb > margin
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
