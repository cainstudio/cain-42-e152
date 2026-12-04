def _gv(g, k, d):
    try:
        v = g[k]
        return d if v is None else v
    except Exception:
        return d

def _is_budget(e):
    return 'BudgetExceeded' in str(type(e))

def _mean(xs):
    return sum(xs) / len(xs) if xs else float('-inf')

def research(g, api):
    parent = api.parent()
    n_prop = max(1, int(_gv(g, 'n_prop', 8)))
    diag_n = int(_gv(g, 'diag_n', 0))
    diag = None
    if diag_n > 0:
        try:
            diag = api.diagnose(parent, 'diag', diag_n)
        except Exception as e:
            if _is_budget(e):
                raise
            diag = None
    frac = float(_gv(g, 'frac_targeted', 0.0))
    n_t = min(n_prop, int(round(n_prop * frac))) if diag else 0
    props = []
    if n_t > 0:
        try:
            props = list(api.targeted(diag['id']))[:n_t]
        except Exception as e:
            if _is_budget(e):
                raise
            props = []
    sigma = float(_gv(g, 'sigma', 0.1))
    p_gene = float(_gv(g, 'p_gene', 0.35))
    div = float(_gv(g, 'diversity', 0.0))
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if div and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    preserve = bool(_gv(g, 'preserve_parent', True))
    cands = props + ([parent] if preserve else [])
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    s1 = max(1, int(_gv(g, 's1', 4)))
    s2 = max(s1, int(_gv(g, 's2', 8)))
    s3 = max(s2, int(_gv(g, 's3', 16)))
    stages = (s1, s2, s3)
    keep = (float(_gv(g, 'keep1', 0.5)), float(_gv(g, 'keep2', 0.5)), 0.0)
    pidx = len(cands) - 1 if preserve else None
    early = float(_gv(g, 'early_abort', 0.0))
    for k, n in enumerate(stages):
        for i in alive:
            need = n - len(scores[i])
            if need > 0:
                scores[i] += list(api.score(cands[i], 'main', len(scores[i]), n))
        means = {i: _mean(scores[i]) for i in alive}
        if k == 0 and early > 0:
            if pidx is None:
                ref = _mean(list(api.score(parent, 'main', 0, n)))
            else:
                ref = means.get(pidx, float('-inf'))
            others = [means[i] for i in alive if i != pidx]
            if others and max(others) < ref + early:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, int(_gv(g, 'conf_n', 16)))
    margin = float(_gv(g, 'accept_margin', 0.0))
    pc = list(api.score(parent, 'conf', 0, conf_n))
    bc = list(api.score(cands[best], 'conf', 0, conf_n))
    gain = _mean(bc) - _mean(pc)
    sub = bool(bc) and bool(pc) and gain > margin
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
