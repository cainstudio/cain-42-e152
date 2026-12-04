"""G1 research procedure, repaired: budget-aware and crash-defensive, same idea."""


def research(g, api):
    g = dict(g) if g else {}
    try:
        parent = api.parent()
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_PARENT', 'n_candidates': 0}

    def left():
        try:
            b = api.budget()
            return int(b.get('left', 0)) if isinstance(b, dict) else 0
        except Exception:
            return 0

    n_diag = int(g.get('diag_n', 0))
    n_prop = max(1, int(g.get('n_prop', 1)))
    conf_n = int(g.get('conf_n', 16))
    diag = None
    if n_diag > 0 and left() > n_diag:
        try:
            d = api.diagnose(parent, 'diag', n_diag)
            if isinstance(d, dict) and 'id' in d:
                diag = d
        except Exception:
            diag = None
    n_t = int(round(n_prop * float(g.get('frac_targeted', 0.0)))) if diag else 0
    props = []
    if n_t > 0:
        try:
            t = api.targeted(diag['id'])
            props = list(t)[:n_t] if t else []
        except Exception:
            props = []
    tries = 0
    sigma = float(g.get('sigma', 0.1))
    p_gene = float(g.get('p_gene', 0.35))
    diversity = float(g.get('diversity', 0.0))
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        try:
            c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        except Exception:
            continue
        if diversity and any(api.dist(c, q) < diversity for q in props):
            continue
        props.append(c)
    preserve = bool(g.get('preserve_parent', True))
    cands = list(props) + ([parent] if preserve else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (int(g.get('s1', 4)), int(g.get('s2', 8)), int(g.get('s3', 16)))
    keep = (float(g.get('keep1', 0.5)), float(g.get('keep2', 0.5)), 0.0)
    early = float(g.get('early_abort', 0))
    for k, n in enumerate(stages):
        need = sum(max(0, n - len(scores[i])) for i in alive)
        if left() < need + 2 * conf_n:
            return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_STOP', 'n_candidates': len(props)}
        try:
            for i in alive:
                got = api.score(cands[i], 'main', len(scores[i]), n)
                scores[i] += list(got)
        except Exception:
            return {'submitted': False, 'successor': None, 'outcome': 'SCORE_FAILED', 'n_candidates': len(props)}
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
        if k == 0 and early > 0 and pidx is not None:
            ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + early:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    if left() < 2 * conf_n:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_STOP_CONF', 'n_candidates': len(props)}
    try:
        pc = list(api.score(parent, 'conf', 0, conf_n))
        bc = list(api.score(cands[best], 'conf', 0, conf_n))
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'CONF_FAILED', 'n_candidates': len(props)}
    denom = max(1, min(len(pc), len(bc)))
    gain = (sum(bc[:denom]) - sum(pc[:denom])) / denom
    sub = gain > float(g.get('accept_margin', 0.0))
    return {'submitted': sub, 'successor': cands[best] if sub else None,
            'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
