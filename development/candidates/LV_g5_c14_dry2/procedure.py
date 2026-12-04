def research(g, api):
    parent = api.parent()
    n_prop = max(1, int(g.get('n_prop', 4)))
    diag_n = int(g.get('diag_n', 0))
    diag = api.diagnose(parent, 'diag', diag_n) if diag_n > 0 else None
    has_diag = isinstance(diag, dict) and 'id' in diag
    n_t = int(round(n_prop * float(g.get('frac_targeted', 0.0)))) if has_diag else 0
    props = []
    if n_t > 0:
        rep = api.targeted(diag['id']) or []
        props = list(rep)[:n_t]
    thr = float(g.get('diversity', 0.0))
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, float(g.get('sigma', 0.1)), genes=True, p_gene=float(g.get('p_gene', 0.35)))
        if thr > 0 and any(api.dist(c, q) < thr for q in props):
            if tries % (2 * n_prop) == 0:
                thr *= 0.5
            continue
        props.append(c)
    pp = bool(g.get('preserve_parent', 1))
    cands = props + ([parent] if pp else [])
    if not cands:
        cands = [parent]
        pp = False
    pidx = len(cands) - 1 if pp else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    s1 = max(1, int(g.get('s1', 10)))
    s2 = max(s1 + 1, int(g.get('s2', 20)))
    s3 = max(s2 + 1, int(g.get('s3', 40)))
    stages = (s1, s2, s3)
    keep = (float(g.get('keep1', 0.5)), float(g.get('keep2', 0.5)))
    for k, n in enumerate(stages):
        for i in alive:
            need = n - len(scores[i])
            if need > 0:
                scores[i] += [float(x) for x in api.score(cands[i], 'main', len(scores[i]), n)]
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
        if k == 0 and float(g.get('early_abort', 0.0)) > 0:
            if pidx is None:
                ps = [float(x) for x in api.score(parent, 'main', 0, n)]
                ref = (sum(ps) / len(ps)) if ps else float('-inf')
            else:
                ref = means.get(pidx, float('-inf'))
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + float(g.get('early_abort', 0.0)):
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    if not alive:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, int(g.get('conf_n', 20)))
    pc = [float(x) for x in api.score(parent, 'conf', 0, conf_n)]
    bc = [float(x) for x in api.score(cands[best], 'conf', 0, conf_n)]
    gain = (sum(bc) - sum(pc)) / conf_n
    sub = gain > float(g.get('accept_margin', 0.0))
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
