def _safe(f, *a, **k):
    try:
        return f(*a, **k)
    except Exception:
        return None

def _dist(api, a, b):
    d = _safe(api.dist, a, b)
    return float('inf') if d is None else d

def research(g, api):
    def gv(k, d):
        try:
            v = g[k]
            return d if v is None else v
        except Exception:
            return d
    parent = _safe(api.parent)
    if parent is None:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_PARENT', 'n_candidates': 0}
    n_prop = max(1, int(gv('n_prop', 8)))
    frac = float(gv('frac_targeted', 0.0))
    diag_n = int(gv('diag_n', 0))
    sigma = float(gv('sigma', 0.1))
    p_gene = float(gv('p_gene', 0.35))
    div = float(gv('diversity', 0.0))
    diag = _safe(api.diagnose, parent, 'diag', diag_n) if diag_n > 0 else None
    props = []
    if isinstance(diag, dict) and 'id' in diag:
        n_t = int(round(n_prop * frac))
        if n_t > 0:
            tg = _safe(api.targeted, diag['id']) or []
            props = list(tg)[:n_t]
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = _safe(api.jitter, parent, sigma, genes=True, p_gene=p_gene)
        if c is None:
            continue
        if div > 0 and any(_dist(api, c, q) < div for q in props):
            continue
        props.append(c)
    preserve = bool(gv('preserve_parent', 0))
    cands = props + ([parent] if preserve else [])
    pidx = len(cands) - 1 if preserve else None
    stages = (int(gv('s1', 20)), int(gv('s2', 40)), int(gv('s3', 80)))
    keep = (float(gv('keep1', 0.5)), float(gv('keep2', 0.5)), 0.0)
    early = float(gv('early_abort', 0.0))
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    def mean(i):
        s = scores[i]
        return sum(s) / len(s) if s else float('-inf')
    for k, n in enumerate(stages):
        for i in alive:
            r = _safe(api.score, cands[i], 'main', len(scores[i]), n) or []
            scores[i] += list(r)
        means = {i: mean(i) for i in alive}
        if k == 0 and early > 0 and alive:
            if pidx is not None:
                ref = means[pidx]
            else:
                pr = _safe(api.score, parent, 'main', 0, n) or []
                ref = sum(pr) / len(pr) if pr else float('-inf')
            others = [v for i, v in means.items() if i != pidx]
            if not others or max(others) < ref + early:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        if not alive:
            break
    if not alive:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = int(gv('conf_n', 40))
    pc = _safe(api.score, parent, 'conf', 0, conf_n)
    bc = _safe(api.score, cands[best], 'conf', 0, conf_n)
    if not pc or not bc:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRM_ERROR', 'n_candidates': len(props)}
    m = min(len(pc), len(bc))
    gain = (sum(bc[:m]) - sum(pc[:m])) / m
    sub = gain > float(gv('accept_margin', 0.0))
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
