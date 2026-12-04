def research(g, api):
    def G(k, d):
        v = g.get(k, d)
        return d if v is None else v
    parent = api.parent()
    diag_n = int(G('diag_n', 0))
    diag = api.diagnose(parent, 'diag', diag_n) if diag_n > 0 else None
    n_prop = max(0, int(G('n_prop', 4)))
    frac = float(G('frac_targeted', 0.0))
    n_t = int(round(n_prop * frac)) if diag else 0
    props = []
    if n_t and diag:
        try:
            props = list(api.targeted(diag.get('id'))[:n_t])
        except Exception:
            props = []
    sigma = float(G('sigma', 0.2))
    p_gene = float(G('p_gene', 0.35))
    div = float(G('diversity', 0.0))
    tries = 0
    while len(props) < n_prop and tries < 20 * max(1, n_prop):
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if div and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    preserve = bool(G('preserve_parent', True))
    cands = props + ([parent] if preserve else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (int(G('s1', 10)), int(G('s2', 20)), int(G('s3', 40)))
    keep = (float(G('keep1', 0.5)), float(G('keep2', 0.5)), 0.0)
    early = float(G('early_abort', 0.0))
    means = {i: float('-inf') for i in alive}
    for k, n in enumerate(stages):
        if n <= 0:
            continue
        for i in alive:
            start = len(scores[i])
            scores[i] += list(api.score(cands[i], 'main', start, start + n))
        means = {i: (sum(scores[i]) / len(scores[i]) if scores[i] else float('-inf')) for i in alive}
        if k == 0 and early > 0:
            if pidx is not None:
                ref = means[pidx]
            else:
                ps = list(api.score(parent, 'main', 0, n))
                ref = sum(ps) / len(ps) if ps else float('-inf')
            others = [v for i, v in means.items() if i != pidx]
            if not others:
                return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': len(props)}
            if max(others) < ref + early:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    if not alive:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, int(G('conf_n', 20)))
    pc = list(api.score(parent, 'conf', 0, conf_n))
    bc = list(api.score(cands[best], 'conf', 0, conf_n))
    denom = max(1, min(len(pc), len(bc)))
    gain = (sum(bc[:denom]) - sum(pc[:denom])) / denom
    sub = gain > float(G('accept_margin', 0.0))
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
