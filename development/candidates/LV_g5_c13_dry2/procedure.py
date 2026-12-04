def research(g, api):
    def G(k, d):
        try:
            v = g[k]
            return d if v is None else v
        except Exception:
            return d
    n_prop = max(1, int(G('n_prop', 4)))
    diag_n = int(G('diag_n', 0))
    frac = float(G('frac_targeted', 0.5))
    sigma = float(G('sigma', 0.3))
    p_gene = float(G('p_gene', 0.35))
    radius0 = float(G('diversity', 0.0))
    preserve = bool(G('preserve_parent', True))
    early = float(G('early_abort', 0.0))
    keep1 = float(G('keep1', 0.5))
    keep2 = float(G('keep2', 0.5))
    s1 = max(1, int(G('s1', 4)))
    s2 = max(1, int(G('s2', 8)))
    s3 = max(1, int(G('s3', 16)))
    conf_n = max(1, int(G('conf_n', 16)))
    margin = float(G('accept_margin', 0.0))
    n_props = 0
    try:
        parent = api.parent()
        diag = None
        if diag_n > 0:
            try:
                diag = api.diagnose(parent, 'diag', diag_n)
            except Exception:
                diag = None
        n_t = int(round(n_prop * frac)) if diag else 0
        props = []
        if n_t and diag is not None:
            try:
                props = list(api.targeted(diag['id']))[:n_t]
            except Exception:
                props = []
        tries = 0
        radius = radius0
        while len(props) < n_prop and tries < 20 * n_prop:
            tries += 1
            c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
            if radius and (api.dist(c, parent) < radius or any(api.dist(c, q) < radius for q in props)):
                if tries % (2 * n_prop) == 0:
                    radius = radius * 0.5
                continue
            props.append(c)
        has_parent = preserve or not props
        cands = props + ([parent] if has_parent else [])
        if not cands:
            cands = [parent]
            has_parent = True
        pidx = len(cands) - 1 if has_parent else None
        n_props = len(props)
        alive = list(range(len(cands)))
        scores = {i: [] for i in alive}
        stages = (s1, s2, s3)
        keep = (keep1, keep2, 0.0)
        means = {}
        for k, n in enumerate(stages):
            for i in alive:
                scores[i] += list(api.score(cands[i], 'main', len(scores[i]), n))
            means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
            if k == 0 and early > 0 and pidx is not None:
                others = [v for i, v in means.items() if i != pidx]
                if not others:
                    return {'submitted': False, 'successor': None, 'outcome': 'PARENT_ONLY', 'n_candidates': n_props}
                if max(others) < means[pidx] + early:
                    return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': n_props}
            nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
            alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        best = alive[0]
        if pidx is not None and best == pidx:
            return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': n_props}
        pc = list(api.score(parent, 'conf', 0, conf_n))
        bc = list(api.score(cands[best], 'conf', 0, conf_n))
        gain = (sum(bc) - sum(pc)) / conf_n
        sub = gain > margin
        return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': n_props}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_OR_ERROR', 'n_candidates': n_props}
