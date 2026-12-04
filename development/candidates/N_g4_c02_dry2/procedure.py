def research(g, api):
    def G(k, d):
        try:
            return g[k]
        except Exception:
            return d
    def is_budget(e):
        return 'BudgetExceeded' in str(type(e))
    def safe(f, *a):
        try:
            return f(*a)
        except Exception as e:
            if is_budget(e):
                raise
            return None
    parent = api.parent()
    diag_n = G('diag_n', 0)
    diag = safe(api.diagnose, parent, 'diag', diag_n) if diag_n > 0 else None
    n_prop = max(1, G('n_prop', 8))
    frac = G('frac_targeted', 0.5)
    has_id = isinstance(diag, dict) and diag.get('id') is not None
    n_t = int(round(n_prop * frac)) if has_id else 0
    tg = safe(api.targeted, diag['id']) if n_t else None
    props = list(tg)[:n_t] if tg else []
    sigma = G('sigma', 0.1)
    p_gene = G('p_gene', 0.35)
    div = G('diversity', 0)
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if div and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    preserve = G('preserve_parent', True)
    cands = props + ([parent] if preserve else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = [n for n in (G('s1', 20), G('s2', 60), G('s3', 0)) if n > 0]
    if not stages:
        stages = [20]
    keep = [G('keep1', 0.5), G('keep2', 0.5), 0.0]
    early = G('early_abort', 0)
    pidx = len(cands) - 1 if preserve else None
    parent_s1 = None
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], 'main', len(scores[i]), n)
        means = {i: sum(scores[i]) / max(1, len(scores[i])) for i in alive}
        if k == 0 and early > 0:
            if parent_s1 is None:
                ps = api.score(parent, 'main', 0, n)
                parent_s1 = sum(ps) / max(1, len(ps))
            ref = means[pidx] if pidx is not None and pidx in means else parent_s1
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + early:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        if k == len(stages) - 1:
            nk = 1
        else:
            nk = max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, G('conf_n', 20))
    pc = api.score(parent, 'conf', 0, conf_n)
    bc = api.score(cands[best], 'conf', 0, conf_n)
    gain = (sum(bc) - sum(pc)) / conf_n
    sub = gain > G('accept_margin', 0.0)
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
