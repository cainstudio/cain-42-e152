def _is_budget(e):
    return 'BudgetExceeded' in str(type(e))


def research(g, api):
    def gp(key, default):
        v = g.get(key, default)
        return default if v is None else v

    parent = api.parent()
    diag_n = int(gp('diag_n', 0))
    diag = None
    if diag_n > 0:
        try:
            diag = api.diagnose(parent, 'diag', diag_n)
        except Exception as e:
            if _is_budget(e):
                raise
            diag = None
    n_prop = max(1, int(gp('n_prop', 1)))
    frac = float(gp('frac_targeted', 0.0))
    has_id = isinstance(diag, dict) and diag.get('id') is not None
    n_t = int(round(n_prop * frac)) if has_id else 0
    props = []
    if n_t > 0:
        try:
            props = list(api.targeted(diag['id']) or [])[:n_t]
        except Exception as e:
            if _is_budget(e):
                raise
            props = []
    sigma = float(gp('sigma', 0.1))
    p_gene = float(gp('p_gene', 0.35))
    diversity = float(gp('diversity', 0.0))
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if diversity > 0 and any(api.dist(c, q) < diversity for q in props):
            continue
        props.append(c)
    preserve = bool(gp('preserve_parent', True))
    cands = props + ([parent] if preserve else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    raw_stages = sorted([max(1, int(gp('s1', 4))), max(1, int(gp('s2', 8))), max(1, int(gp('s3', 16)))])
    stages = tuple(raw_stages)
    keep = (float(gp('keep1', 0.5)), float(gp('keep2', 0.5)), 0.0)
    early = float(gp('early_abort', 0.0))
    for k, n in enumerate(stages):
        for i in alive:
            if len(scores[i]) < n:
                got = list(api.score(cands[i], 'main', len(scores[i]), n) or [])
                scores[i] += got
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
        if k == 0 and early > 0:
            if pidx is None:
                pa = list(api.score(parent, 'main', 0, n) or [])
                ref = (sum(pa) / len(pa)) if pa else float('-inf')
                others = list(means.values())
            else:
                ref = means[pidx]
                others = [v for i, v in means.items() if i != pidx]
            if not others or max(others) < ref + early:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == len(stages) - 1 else max(1, int(round(len(alive) * keep[min(k, 2)])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        if not alive:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_SURVIVORS', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, int(gp('conf_n', 16)))
    accept = float(gp('accept_margin', 0.0))
    pc = list(api.score(parent, 'conf', 0, conf_n) or [])
    bc = list(api.score(cands[best], 'conf', 0, conf_n) or [])
    m = min(len(pc), len(bc))
    gain = ((sum(bc[:m]) - sum(pc[:m])) / m) if m > 0 else 0.0
    sub = gain > accept
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
