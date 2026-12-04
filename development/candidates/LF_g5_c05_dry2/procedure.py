def research(g, api):
    parent = api.parent()
    diag = None
    if g.get('diag_n', 0) > 0:
        try:
            diag = api.diagnose(parent, 'diag', g['diag_n'])
        except Exception:
            diag = None
    diag_id = diag.get('id') if isinstance(diag, dict) else None
    n_t = int(round(g.get('n_prop', 0) * g.get('frac_targeted', 0.0))) if diag_id is not None else 0
    props = []
    if n_t > 0:
        try:
            props = list(api.targeted(diag_id) or [])[:n_t]
        except Exception:
            props = []
    n_prop = int(g.get('n_prop', 0))
    tries = 0
    while len(props) < n_prop and tries < 20 * max(1, n_prop):
        tries += 1
        try:
            c = api.jitter(parent, g.get('sigma', 0.1), genes=True, p_gene=g.get('p_gene', 0.35))
        except Exception:
            break
        div = g.get('diversity', 0)
        if div and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    preserve = bool(g.get('preserve_parent', False))
    cands = props + ([parent] if preserve else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (g.get('s1', 1), g.get('s2', 1), g.get('s3', 1))
    keep = (g.get('keep1', 0.5), g.get('keep2', 0.5))
    conf_n = int(g.get('conf_n', 1))
    reserve = 2 * conf_n
    early = g.get('early_abort', 0)
    for k, n_req in enumerate(stages):
        try:
            left = api.budget()['left']
        except Exception:
            return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_LOW', 'n_candidates': len(props)}
        avail = left - reserve
        if avail < len(alive):
            return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_LOW', 'n_candidates': len(props)}
        n = min(int(n_req), avail // len(alive))
        if n <= 0:
            return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_LOW', 'n_candidates': len(props)}
        try:
            for i in alive:
                start = len(scores[i])
                scores[i] += list(api.score(cands[i], 'main', start, start + n))
        except Exception:
            return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_LOW', 'n_candidates': len(props)}
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
        if k == 0 and early > 0 and len(alive) > 1:
            ref = None
            if pidx is not None:
                ref = means.get(pidx)
            else:
                try:
                    if api.budget()['left'] - reserve >= n:
                        pr = list(api.score(parent, 'main', 0, n))
                        ref = sum(pr) / len(pr) if pr else None
                except Exception:
                    ref = None
            others = [v for i, v in means.items() if i != pidx]
            if ref is not None and others and max(others) < ref + early:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k] if k < len(keep) else len(alive) * 0.5)))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    try:
        pc = list(api.score(parent, 'conf', 0, conf_n))
        bc = list(api.score(cands[best], 'conf', 0, conf_n))
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_LOW', 'n_candidates': len(props)}
    m = min(len(pc), len(bc))
    d = [bc[j] - pc[j] for j in range(m)]
    if not d:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    gain = sum(d) / len(d)
    h = len(d) // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = gain > g.get('accept_margin', 0.0) and halves_ok
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
