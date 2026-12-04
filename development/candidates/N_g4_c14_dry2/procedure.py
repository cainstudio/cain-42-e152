def research(g, api):
    parent = api.parent()
    props = []
    try:
        diag = None
        if g['diag_n'] > 0:
            diag = api.diagnose(parent, 'diag', g['diag_n'])
        n_t = int(round(g['n_prop'] * g['frac_targeted'])) if diag else 0
        if n_t:
            rules = api.targeted(diag['id']) or []
            props = [c for c in list(rules)[:n_t] if c is not None]
        tries = 0
        while len(props) < g['n_prop'] and tries < 20 * max(1, g['n_prop']):
            tries += 1
            c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
            known = props + [parent]
            if g['diversity'] and any(api.dist(c, q) < g['diversity'] for q in known):
                continue
            props.append(c)
        cands = props + ([parent] if g['preserve_parent'] else [])
        if not cands:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
        pidx = len(cands) - 1 if g['preserve_parent'] else None
        scores = {i: [] for i in range(len(cands))}
        def extend(i, target):
            if target > len(scores[i]):
                scores[i] = scores[i] + list(api.score(cands[i], 'main', len(scores[i]), target))
        def mean_of(i):
            return sum(scores[i]) / len(scores[i]) if scores[i] else float('-inf')
        alive = list(range(len(cands)))
        stages = (g['s1'], g['s2'], g['s3'])
        keep = (g['keep1'], g['keep2'], 0.0)
        for k, n in enumerate(stages):
            for i in alive:
                extend(i, n)
            means = {i: mean_of(i) for i in alive}
            if k == 0 and g['early_abort'] > 0 and n > 0:
                if pidx is not None:
                    ref = means[pidx]
                else:
                    pscores = list(api.score(parent, 'main', 0, n))
                    ref = sum(pscores) / len(pscores) if pscores else float('-inf')
                others = [v for i, v in means.items() if i != pidx]
                if others and max(others) < ref + g['early_abort']:
                    return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
            nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
            alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        best = alive[0]
        if pidx is not None and best == pidx:
            return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
        cn = max(1, g['conf_n'])
        pc = list(api.score(parent, 'conf', 0, cn))
        bc = list(api.score(cands[best], 'conf', 0, cn))
        gain = (sum(bc) - sum(pc)) / cn
        sub = gain > g['accept_margin']
        return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'ABORTED_ERROR', 'n_candidates': len(props)}
