def research(g, api):
    def left():
        try:
            return int(api.budget()['left'])
        except Exception:
            return 0
    def abort(tag, n):
        return {'submitted': False, 'successor': None, 'outcome': tag, 'n_candidates': n}
    try:
        parent = api.parent()
    except Exception:
        return abort('NO_PARENT', 0)
    preserve = bool(g.get('preserve_parent', True))
    n_prop = max(1, int(g.get('n_prop', 8)))
    sigma = float(g.get('sigma', 0.1))
    pg = float(g.get('p_gene', 0.35))
    div = float(g.get('diversity', 0.0))
    accept = float(g.get('accept_margin', 0.0))
    z = float(g.get('z', 1.0))
    conf_n = int(g.get('conf_n', 0))
    stages = (int(g.get('s1', 4)), int(g.get('s2', 8)), int(g.get('s3', 16)))
    keep = (float(g.get('keep1', 0.5)), float(g.get('keep2', 0.5)))
    early = float(g.get('early_abort', 0.0))
    diag = None
    dn = int(g.get('diag_n', 0))
    if dn > 0 and left() >= dn:
        try:
            diag = api.diagnose(parent, 'diag', dn)
        except Exception:
            diag = None
    n_t = int(round(n_prop * float(g.get('frac_targeted', 0.0)))) if diag else 0
    props = []
    if n_t > 0:
        try:
            props = list(api.targeted(diag['id']) or [])[:n_t]
        except Exception:
            props = []
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        try:
            c = api.jitter(parent, sigma, genes=True, p_gene=pg)
            if div and any(api.dist(c, q) < div for q in props):
                continue
        except Exception:
            continue
        props.append(c)
    cands = list(props) + ([parent] if preserve else [])
    if not cands:
        return abort('NO_CANDIDATES', 0)
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    for k, n in enumerate(stages):
        need = sum(max(0, n - len(scores[i])) for i in alive)
        if need > left():
            return abort('BUDGET_STOP', len(props))
        try:
            for i in alive:
                got = api.score(cands[i], 'main', len(scores[i]), n)
                scores[i] += list(got)
        except Exception:
            return abort('BUDGET_STOP', len(props))
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
        if k == 0 and early > 0 and pidx is not None:
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < means[pidx] + early:
                return abort('EARLY_ABORT', len(props))
        if k < len(keep):
            nk = max(1, int(round(len(alive) * keep[k])))
        else:
            nk = 1
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return abort('PARENT_WON_SCREEN', len(props))
    if conf_n <= 0 or left() < 2 * conf_n:
        return abort('NO_CONFIRM_BUDGET', len(props))
    try:
        pc = list(api.score(parent, 'conf', 0, conf_n))
        bc = list(api.score(cands[best], 'conf', 0, conf_n))
    except Exception:
        return abort('NO_CONFIRM_BUDGET', len(props))
    d = [b - p for b, p in zip(bc, pc)]
    m = len(d)
    if m == 0:
        return abort('CONFIRMATION_REJECTED', len(props))
    gain = sum(d) / m
    var = sum((x - gain) ** 2 for x in d) / (m - 1) if m > 1 else 0.0
    se = (var / m) ** 0.5
    lcb = gain - z * se
    h = m // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = lcb > accept and halves_ok
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
