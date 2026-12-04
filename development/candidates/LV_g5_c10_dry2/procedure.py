def research(g, api):
    gg = lambda k, d: g.get(k, d) if isinstance(g, dict) else d
    parent = api.parent()
    diag = None
    diag_n = int(gg('diag_n', 0))
    if diag_n > 0:
        diag = api.diagnose(parent, 'diag', diag_n)
    n_prop = max(0, int(gg('n_prop', 0)))
    n_t = int(round(n_prop * gg('frac_targeted', 0.0))) if diag else 0
    props = []
    if n_t and diag:
        try:
            props = list(api.targeted(diag['id'])[:n_t])
        except Exception:
            props = []
    tries = 0
    while len(props) < n_prop and tries < 20 * max(1, n_prop):
        tries += 1
        c = api.jitter(parent, gg('sigma', 0.1), genes=True, p_gene=gg('p_gene', 0.35))
        dv = gg('diversity', 0)
        if dv and any(api.dist(c, q) < dv for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if gg('preserve_parent', False) else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    s1 = max(1, int(gg('s1', 10)))
    s2 = max(s1, int(gg('s2', 20)))
    s3 = max(s2, int(gg('s3', 40)))
    stages = (s1, s2, s3)
    keep = (gg('keep1', 0.5), gg('keep2', 0.5), 0.0)
    pidx = len(cands) - 1 if gg('preserve_parent', False) else None
    early = gg('early_abort', 0)
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += list(api.score(cands[i], 'main', len(scores[i]), n))
        means = {i: sum(scores[i]) / max(1, len(scores[i])) for i in alive}
        if k == 0 and early > 0:
            if pidx is None:
                ps = list(api.score(parent, 'main', 0, n))
                ref = sum(ps) / max(1, len(ps))
            else:
                ref = means.get(pidx, float('-inf'))
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + early:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    if not alive:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, int(gg('conf_n', 20)))
    h = max(1, conf_n // 2)
    pc = list(api.score(parent, 'conf', 0, h))
    bc = list(api.score(cands[best], 'conf', 0, h))
    if (sum(bc) - sum(pc)) / h < gg('accept_margin', 0.0) - gg('early_cut', 0.0):
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    pc += list(api.score(parent, 'conf', h, conf_n))
    bc += list(api.score(cands[best], 'conf', h, conf_n))
    denom = max(1, conf_n)
    gain = (sum(bc) - sum(pc)) / denom
    sub = gain > gg('accept_margin', 0.0)
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
