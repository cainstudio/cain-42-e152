import math
import statistics

def research(g, api):
    def gv(k, d):
        try:
            v = g.get(k, d)
            return d if v is None else v
        except Exception:
            return d
    parent = api.parent()
    diag_n = int(gv('diag_n', 0))
    diag = None
    if diag_n > 0 and api.budget()['left'] >= diag_n:
        diag = api.diagnose(parent, 'diag', diag_n)
    n_prop = max(1, int(gv('n_prop', 8)))
    frac = float(gv('frac_targeted', 0.0))
    n_t = int(round(n_prop * frac)) if diag else 0
    props = []
    if n_t and diag:
        try:
            props = list(api.targeted(diag['id'])[:n_t])
        except Exception:
            props = []
    sigma = float(gv('sigma', 0.2))
    p_gene = float(gv('p_gene', 0.35))
    div = float(gv('diversity', 0.0))
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if div and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    preserve = bool(gv('preserve_parent', 1))
    cands = list(props) + ([parent] if preserve else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = []
    prev = 0
    for key, default in (('s1', 8), ('s2', 16), ('s3', 32)):
        prev = max(prev + 1, int(gv(key, default)))
        stages.append(prev)
    keep = (float(gv('keep1', 0.5)), float(gv('keep2', 0.5)))
    early = float(gv('early_abort', 0.0))
    for k, n in enumerate(stages):
        for i in alive:
            need = n - len(scores[i])
            if need > 0:
                if api.budget()['left'] < need:
                    return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_STOP', 'n_candidates': len(props)}
                got = api.score(cands[i], 'main', len(scores[i]), n)
                scores[i] += list(got)
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive if scores[i]}
        if not means:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_SCORES', 'n_candidates': len(props)}
        if k == 0 and early > 0:
            if pidx is None:
                pref = api.score(parent, 'main', 0, n)
                ref = sum(pref) / len(pref) if pref else float('-inf')
            else:
                ref = means.get(pidx, float('-inf'))
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + early:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means.get(i, float('-inf')), i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    m = max(2, int(gv('conf_n', 16)))
    if api.budget()['left'] < 2 * m:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CONF_BUDGET', 'n_candidates': len(props)}
    pc = list(api.score(parent, 'conf', 0, m))
    bc = list(api.score(cands[best], 'conf', 0, m))
    L = min(len(pc), len(bc))
    if L < 2:
        return {'submitted': False, 'successor': None, 'outcome': 'CONF_SHORT', 'n_candidates': len(props)}
    d = [bc[j] - pc[j] for j in range(L)]
    mu = sum(d) / L
    sd = statistics.stdev(d)
    se = sd / math.sqrt(L) if sd > 0 else 1e-12
    t = mu / se
    h = L // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = mu > float(gv('accept_margin', 0.0)) and t > float(gv('t_min', 2.0)) and halves_ok
    return {'submitted': bool(sub), 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
