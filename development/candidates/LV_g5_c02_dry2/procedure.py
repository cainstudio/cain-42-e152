def research(g, api):
    try:
        parent = api.parent()
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_PARENT', 'n_candidates': 0}
    props = []
    diag = None
    if g['diag_n'] > 0:
        try:
            diag = api.diagnose(parent, 'diag', g['diag_n'])
        except Exception:
            diag = None
    n_t = int(round(g['n_prop'] * g['frac_targeted'])) if diag else 0
    if n_t > 0:
        try:
            props = list(api.targeted(diag['id']) or [])[:n_t]
        except Exception:
            props = []
    tries = 0
    while len(props) < g['n_prop'] and tries < 20 * max(1, g['n_prop']):
        tries += 1
        try:
            c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        except Exception:
            continue
        try:
            if g['diversity'] and any(api.dist(c, q) < g['diversity'] for q in props):
                continue
        except Exception:
            pass
        props.append(c)
    cands = props + ([parent] if g['preserve_parent'] else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if g['preserve_parent'] else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (int(g['s1']), int(g['s2']), int(g['s3']))
    keep = (g['keep1'], g['keep2'], 0.0)
    parent_scores = []
    try:
        for k, n in enumerate(stages):
            if n <= 0:
                continue
            for i in alive:
                need = n - len(scores[i])
                if need > 0:
                    scores[i] += list(api.score(cands[i], 'main', len(scores[i]), n))
            means = {i: (sum(scores[i]) / len(scores[i]) if scores[i] else float('-inf')) for i in alive}
            if k == 0 and g['early_abort'] > 0:
                if pidx is not None:
                    ref = means[pidx]
                else:
                    parent_scores = list(api.score(parent, 'main', 0, n))
                    ref = sum(parent_scores) / len(parent_scores) if parent_scores else float('-inf')
                others = [v for i, v in means.items() if i != pidx]
                if not others or max(others) < ref + g['early_abort']:
                    return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
            nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
            alive = sorted(alive, key=lambda i: (-means[i], i != pidx, i))[:nk]
        best = alive[0]
        if pidx is not None and best == pidx:
            return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
        conf_n = int(g['conf_n'])
        if conf_n <= 0:
            return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
        pc = list(api.score(parent, 'conf', 0, conf_n))
        bc = list(api.score(cands[best], 'conf', 0, conf_n))
        if not pc or not bc:
            return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
        gain = (sum(bc) / len(bc)) - (sum(pc) / len(pc))
        sub = gain > g['accept_margin']
        return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_OR_ERROR', 'n_candidates': len(props)}
