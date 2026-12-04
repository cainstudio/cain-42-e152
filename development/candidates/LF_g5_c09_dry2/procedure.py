import math

def research(g, api):
    def gi(k, d=0):
        try:
            return int(round(float(g.get(k, d))))
        except Exception:
            return d
    def gf(k, d=0.0):
        try:
            return float(g.get(k, d))
        except Exception:
            return d
    n_prop = max(0, gi('n_prop', 1))
    diag_n = gi('diag_n', 0)
    diag = None
    if diag_n > 0:
        try:
            diag = api.diagnose(parent_cfg(api), 'diag', diag_n)
        except Exception:
            diag = None
    parent = api.parent()
    frac = gf('frac_targeted', 0.0)
    n_t = int(round(n_prop * frac)) if (diag and isinstance(diag, dict) and 'id' in diag) else 0
    props = []
    if n_t > 0:
        try:
            tl = list(api.targeted(diag['id']) or [])
            props = tl[:n_t]
        except Exception:
            props = []
    sigma = gf('sigma', 0.1)
    p_gene = gf('p_gene', 0.35)
    diversity = gf('diversity', 0.0)
    tries = 0
    while len(props) < n_prop and tries < 20 * max(1, n_prop):
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if diversity > 0 and any(api.dist(c, q) < diversity for q in props):
            continue
        props.append(c)
    preserve = bool(g.get('preserve_parent', False))
    cands = props + ([parent] if preserve else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    stages = (max(0, gi('s1', 1)), max(0, gi('s2', 0)), max(0, gi('s3', 0)))
    keep = (gf('keep1', 0.5), gf('keep2', 0.5), 0.0)
    early = gf('early_abort', 0.0)
    pidx = len(cands) - 1 if preserve else None
    for k, n in enumerate(stages):
        if n <= 0 or not alive:
            continue
        for i in alive:
            scores[i] += list(api.score(cands[i], 'main', len(scores[i]), len(scores[i]) + n) or [])
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
        if k == 0 and early > 0:
            if pidx is None:
                ps = list(api.score(parent, 'main', 0, n) or [])
                ref = (sum(ps) / len(ps)) if ps else float('-inf')
                rivals = [means[i] for i in alive]
            else:
                ref = means.get(pidx, float('-inf'))
                rivals = [means[i] for i in alive if i != pidx]
            if rivals and max(rivals) < ref + early:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        if k == 2:
            nk = 1
        else:
            nk = max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    if not alive:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_SURVIVOR', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, gi('conf_n', 4))
    pc = list(api.score(parent, 'conf', 0, conf_n) or [])
    bc = list(api.score(cands[best], 'conf', 0, conf_n) or [])
    m = min(len(pc), len(bc))
    d = [bc[j] - pc[j] for j in range(m)]
    if not d:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CONFIRMATION', 'n_candidates': len(props)}
    gain = sum(d) / len(d)
    h = len(d) // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    var = sum((x - gain) ** 2 for x in d) / max(1, len(d) - 1)
    se = math.sqrt(var / len(d)) if len(d) > 1 else 0.0
    lcb_ok = gain - 1.0 * se > gf('accept_margin', 0.0)
    sub = bool(lcb_ok and halves_ok)
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}

def parent_cfg(api):
    return api.parent()
