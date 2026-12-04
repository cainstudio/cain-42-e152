def research(g, api):
    def _left():
        try:
            return api.budget()['left']
        except Exception:
            return 0
    def _score(cfg, pool, start, end):
        try:
            return list(api.score(cfg, pool, start, end))
        except Exception:
            return None
    parent = api.parent()
    conf_n = max(1, int(g['conf_n']))
    diag = None
    if g['diag_n'] > 0 and _left() > 2 * conf_n + g['diag_n']:
        try:
            diag = api.diagnose(parent, 'diag', int(g['diag_n']))
        except Exception:
            diag = None
    n_prop = max(1, int(g['n_prop']))
    n_t = int(round(n_prop * g['frac_targeted'])) if diag else 0
    props = []
    if n_t and diag:
        try:
            props = list(api.targeted(diag['id'])[:n_t])
        except Exception:
            props = []
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        if g['diversity'] and tries < 10 * n_prop and any(api.dist(c, q) < g['diversity'] for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if g['preserve_parent'] else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    reserve = 2 * conf_n
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    stages = [max(1, int(g['s1'])), max(1, int(g['s2'])), max(1, int(g['s3']))]
    keep = [g['keep1'], g['keep2'], 0.0]
    pidx = len(cands) - 1 if g['preserve_parent'] else None
    for k, n in enumerate(stages):
        need = len(alive) * n
        if _left() - need < reserve:
            return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_LOW', 'n_candidates': len(props)}
        for i in alive:
            r = _score(cands[i], 'main', len(scores[i]), len(scores[i]) + n)
            if r is None:
                return {'submitted': False, 'successor': None, 'outcome': 'SCORE_FAILED', 'n_candidates': len(props)}
            scores[i] += r
        means = {i: sum(scores[i]) / max(1, len(scores[i])) for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is not None:
                ref = means[pidx]
            else:
                ps = _score(parent, 'main', 0, n) or [0.0]
                ref = sum(ps) / max(1, len(ps))
            others = [v for i, v in means.items() if i != pidx]
            if not others or max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    if _left() < 2 * conf_n:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_LOW', 'n_candidates': len(props)}
    pc = _score(parent, 'conf', 0, conf_n)
    bc = _score(cands[best], 'conf', 0, conf_n)
    if pc is None or bc is None:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRM_FAILED', 'n_candidates': len(props)}
    gain = (sum(bc) - sum(pc)) / conf_n
    sub = gain > g['accept_margin']
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
