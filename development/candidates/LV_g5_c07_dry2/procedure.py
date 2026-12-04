def research(g, api):
    def I(x, d=0):
        try:
            return int(round(float(x)))
        except Exception:
            return d
    n_prop = max(1, I(g.get('n_prop', 4), 4))
    diag_n = max(0, I(g.get('diag_n', 0), 0))
    s = [max(1, I(g.get('s1', 4), 4)), max(1, I(g.get('s2', 8), 8)), max(1, I(g.get('s3', 16), 16))]
    keep = (float(g.get('keep1', 0.5)), float(g.get('keep2', 0.5)))
    nc = max(1, I(g.get('conf_n', 8), 8))
    sigma = float(g.get('sigma', 0.1))
    p_gene = float(g.get('p_gene', 0.35))
    div = float(g.get('diversity', 0.0) or 0.0)
    frac = float(g.get('frac_targeted', 0.0) or 0.0)
    early = float(g.get('early_abort', 0.0) or 0.0)
    margin = float(g.get('accept_margin', 0.0) or 0.0)
    parent = api.parent()
    diag = None
    if diag_n > 0 and api.budget()['left'] >= diag_n:
        try:
            diag = api.diagnose(parent, 'main', diag_n)
        except Exception:
            diag = None
    n_t = int(round(n_prop * frac)) if diag else 0
    props = []
    if n_t and diag:
        try:
            props = list(api.targeted(diag['id'])[:n_t])
        except Exception:
            props = []
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if div and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if g.get('preserve_parent', True) else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if g.get('preserve_parent', True) else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    cum = 0
    for k, st in enumerate(s):
        cum += st
        left = api.budget()['left']
        for i in alive:
            need = cum - len(scores[i])
            if need <= 0:
                continue
            need = min(need, max(0, left))
            if need <= 0:
                break
            try:
                got = list(api.score(cands[i], 'main', len(scores[i]), len(scores[i]) + need))
            except Exception:
                got = []
            scores[i] += got
            left -= len(got)
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
        if k == 0 and early > 0 and pidx is not None:
            ref = means[pidx]
            others = [means[i] for i in alive if i != pidx]
            if others and ref != float('-inf') and max(others) < ref + early:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    if api.budget()['left'] < 2 * nc:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_LOW', 'n_candidates': len(props)}
    pc = list(api.score(parent, 'conf', 0, nc))
    bc = list(api.score(cands[best], 'conf', 0, nc))
    if not pc or not bc:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    gain = (sum(bc) / len(bc)) - (sum(pc) / len(pc))
    sub = gain > margin
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
