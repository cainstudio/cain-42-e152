def research(g, api):
    parent = api.parent()
    diag = None
    dn = int(g.get('diag_n', 0) or 0)
    if dn > 0:
        try:
            diag = api.diagnose(parent, 'diag', dn)
        except Exception:
            diag = None
    did = diag.get('id') if isinstance(diag, dict) else None
    n_prop = max(1, int(g['n_prop']))
    n_t = int(round(n_prop * g['frac_targeted'])) if did is not None else 0
    props = []
    if n_t > 0:
        try:
            props = list(api.targeted(did) or [])[:n_t]
        except Exception:
            props = []
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        if g['diversity'] and any(api.dist(c, q) < g['diversity'] for q in props):
            continue
        props.append(c)
    cands = props + ([parent] if g['preserve_parent'] else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if g['preserve_parent'] else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (max(1, int(g['s1'])), max(1, int(g['s2'])), max(1, int(g['s3'])))
    keeps = (g['keep1'], g['keep2'])
    parent_main = []

    def mean_of(xs):
        return sum(xs) / len(xs) if xs else float('-inf')

    for k, n in enumerate(stages):
        for i in alive:
            have = len(scores[i])
            if have < n:
                scores[i] = scores[i] + list(api.score(cands[i], 'main', have, n))
        means = {i: mean_of(scores[i]) for i in alive}
        if k == 0 and g['early_abort'] > 0:
            if pidx is None:
                parent_main = list(api.score(parent, 'main', 0, n))
                ref = mean_of(parent_main)
            else:
                ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            if not others or max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        if k == 2:
            nk = 1
        else:
            nk = max(1, int(round(len(alive) * keeps[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, int(g['conf_n']))
    pc = list(api.score(parent, 'conf', 0, conf_n))
    bc = list(api.score(cands[best], 'conf', 0, conf_n))
    m = min(len(pc), len(bc))
    if m == 0:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    gain = (sum(bc[:m]) - sum(pc[:m])) / m
    sub = gain > g['accept_margin']
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
