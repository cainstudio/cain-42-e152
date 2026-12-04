import math
import random
import statistics

def _safe_score(api, cfg, pool, start, end):
    if end <= start:
        return []
    try:
        out = api.score(cfg, pool, start, end)
    except Exception:
        raise
    return list(out) if out is not None else []

def research(g, api):
    parent = api.parent()
    diag = None
    if g.get('diag_n', 0) > 0:
        d = api.diagnose(parent, 'diag', int(g['diag_n']))
        if d and d.get('id') is not None:
            diag = d
    n_prop = max(1, int(g['n_prop']))
    n_t = int(round(n_prop * g['frac_targeted'])) if diag else 0
    props = []
    if diag and n_t > 0:
        targeted = api.targeted(diag['id']) or []
        props = [c for c in list(targeted)[:n_t] if c is not None]
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        if g.get('diversity') and any(api.dist(c, q) < g['diversity'] for q in props):
            continue
        props.append(c)
    cands = list(props)
    if g.get('preserve_parent'):
        cands.append(parent)
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if g.get('preserve_parent') else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (g['s1'], g['s2'], g['s3'])
    keep = (g['keep1'], g['keep2'], 0.0)
    for k, n in enumerate(stages):
        n = max(1, int(n))
        for i in alive:
            if len(scores[i]) < n:
                scores[i] = scores[i] + _safe_score(api, cands[i], 'main', len(scores[i]), n)
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
        if k == 0 and g.get('early_abort', 0) > 0:
            if pidx is None:
                pref = _safe_score(api, parent, 'main', 0, n)
                ref = (sum(pref) / len(pref)) if pref else 0.0
            else:
                ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        if k == 2:
            nk = 1
        else:
            nk = max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        if not alive:
            break
    if not alive:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_SURVIVORS', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = max(1, int(g.get('conf_n', 1)))
    pc = _safe_score(api, parent, 'conf', 0, conf_n)
    bc = _safe_score(api, cands[best], 'conf', 0, conf_n)
    m = min(len(pc), len(bc))
    if m == 0:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_EMPTY', 'n_candidates': len(props)}
    diffs = [bc[j] - pc[j] for j in range(m)]
    gain = sum(diffs) / m
    sd = statistics.pstdev(diffs) if m > 1 else 0.0
    se = sd / math.sqrt(m)
    z = g.get('conf_z', 1.0)
    sub = gain > g['accept_margin'] + z * se
    return {'submitted': bool(sub), 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
