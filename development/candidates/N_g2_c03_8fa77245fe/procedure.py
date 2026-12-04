import math
import statistics

def diverse_props(cands, targeted, n_prop, floor, dist):
    props = []
    for t in targeted:
        if len(props) >= n_prop:
            break
        if all(dist(t, p) >= floor for p in props):
            props.append(t)
    pool = [c for c in cands if all(dist(c, p) >= floor for p in props)] if props else list(cands)
    while len(props) < n_prop and pool:
        best = max(pool, key=lambda c: min((dist(c, p) for p in props), default=float('inf')))
        props.append(best)
        pool = [c for c in pool if c is not best and all(dist(c, p) >= floor for p in props)]
    return props

def research(g, api):
    parent = api.parent()
    try:
        left = api.budget()['left']
        n_diag = max(4, min(30, left // 12))
        d = api.diagnose(parent, 'diag', n_diag)
        tg = list(api.targeted(d['id'], parent))
        rnd = [api.jitter(parent, 0.1) for _ in range(4)]
        cands = tg + rnd
        props = diverse_props(cands, tg, 4, 0.2, api.dist)
        if not props:
            return {'submitted': False, 'successor': None, 'outcome': 'no_proposals', 'n_candidates': len(cands)}
        k = 16
        scored = []
        for p in props:
            u = api.score(p, 'diag', 0, k)
            scored.append((sum(u) / len(u), p))
        scored.sort(key=lambda x: -x[0])
        best = scored[0][1]
        n = min(40, api.budget()['left'] // 2)
        if n < 4:
            return {'submitted': False, 'successor': None, 'outcome': 'no_budget', 'n_candidates': len(cands)}
        pu = api.score(parent, 'conf', 0, n)
        bu = api.score(best, 'conf', 0, n)
        diff = [y - x for x, y in zip(pu, bu)]
        mean = sum(diff) / len(diff)
        sd = statistics.pstdev(diff)
        se = sd / math.sqrt(len(diff)) if sd > 0 else 1e-9
        if mean > 2 * se and mean > 0:
            return {'submitted': True, 'successor': best, 'outcome': 'promoted', 'n_candidates': len(cands)}
        return {'submitted': False, 'successor': None, 'outcome': 'no_promotion', 'n_candidates': len(cands)}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_or_error', 'n_candidates': 0}
