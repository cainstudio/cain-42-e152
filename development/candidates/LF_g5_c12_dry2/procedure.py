def research(g, api):
    def gv(k, d):
        v = g.get(k, None)
        return d if v is None else v
    parent = api.parent()
    n_prop = max(1, int(gv('n_prop', 8)))
    sigma = float(gv('sigma', 0.2))
    p_gene = float(gv('p_gene', 0.35))
    floor = float(gv('diversity', 0.0))
    frac_t = float(gv('frac_targeted', 0.0))
    diag_n = int(gv('diag_n', 0))
    preserve = bool(gv('preserve_parent', True))
    early = float(gv('early_abort', 0.0))
    accept = float(gv('accept_margin', 0.0))
    conf_n = max(1, int(gv('conf_n', 8)))
    stages = (max(1, int(gv('s1', 4))), max(1, int(gv('s2', 8))), max(1, int(gv('s3', 16))))
    keep = (float(gv('keep1', 0.5)), float(gv('keep2', 0.5)))
    try:
        diag = None
        if diag_n > 0 and api.budget()['left'] >= diag_n:
            diag = api.diagnose(parent, 'diag', diag_n)
        n_t = int(round(n_prop * frac_t)) if diag else 0
        props = list(api.targeted(diag['id'])[:n_t]) if n_t else []
        tries = 0
        while len(props) < n_prop and tries < 20 * n_prop:
            tries += 1
            c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
            if floor and api.dist(c, parent) < 0.5 * floor:
                continue
            if floor and any(api.dist(c, q) < floor for q in props):
                continue
            props.append(c)
        cands = props + ([parent] if preserve else [])
        if not cands:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
        alive = list(range(len(cands)))
        scores = {i: [] for i in range(len(cands))}
        pidx = len(cands) - 1 if preserve else None
        for k, n in enumerate(stages):
            for i in alive:
                need = n - len(scores[i])
                if need > 0:
                    scores[i] += list(api.score(cands[i], 'main', len(scores[i]), len(scores[i]) + need))
            means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
            if k == 0 and early > 0 and pidx is not None:
                ref = means[pidx]
                others = [v for i, v in means.items() if i != pidx]
                if others and max(others) < ref + early:
                    return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
            if k < 2:
                nk = max(1, int(round(len(alive) * keep[k])))
            else:
                nk = 1
            alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        if not alive:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_SURVIVORS', 'n_candidates': len(props)}
        best = alive[0]
        if pidx is not None and best == pidx:
            return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
        pc = list(api.score(parent, 'conf', 0, conf_n))
        bc = list(api.score(cands[best], 'conf', 0, conf_n))
        m = min(len(pc), len(bc))
        if m == 0:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_CONF', 'n_candidates': len(props)}
        d = [bc[j] - pc[j] for j in range(m)]
        gain = sum(d) / m
        h = m // 2
        halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
        sub = gain > accept and halves_ok
        return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_EXCEEDED', 'n_candidates': 0}
