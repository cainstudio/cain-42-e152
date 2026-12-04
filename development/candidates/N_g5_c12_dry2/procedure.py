import math, random
def _md(api, c, pool):
    if not pool:
        return float('inf')
    return min(api.dist(c, p) for p in pool)
def select_diverse(api, parent, props, n_need, threshold):
    M = max(4 * n_need, n_need + 8)
    cands = [api.jitter(parent, 0.3) for _ in range(M)]
    chosen = []
    pool = list(props)
    while len(chosen) < n_need and cands:
        dists = [_md(api, c, pool) for c in cands]
        i = max(range(len(cands)), key=lambda k: dists[k])
        c = cands.pop(i)
        d = dists[i]
        if threshold > 0 and d < threshold:
            continue
        chosen.append(c)
        pool.append(c)
    return chosen
def _mean(xs):
    return sum(xs) / len(xs) if xs else 0.0
def research(g, api):
    parent = api.parent()
    n_prop = 8
    threshold = 0.0
    try:
        chosen = select_diverse(api, parent, [], n_prop, threshold)
        k = 0
        while len(chosen) < n_prop and k < 20:
            chosen.append(api.jitter(parent, 0.6))
            k += 1
        if not chosen:
            return {'submitted': False, 'successor': None, 'outcome': 'no_candidates', 'n_candidates': 0}
        alive = list(range(len(chosen)))
        sums = {i: [] for i in alive}
        start = 0
        step = 8
        while len(alive) > 1 and api.budget()['left'] >= step * len(alive):
            for i in alive:
                sums[i].extend(api.score(chosen[i], 'main', start, start + step))
            start += step
            alive.sort(key=lambda i: -_mean(sums[i]))
            alive = alive[:max(1, len(alive) // 2)]
        best = alive[0]
        if api.budget()['left'] >= 32:
            pc = api.score(parent, 'conf', 0, 16)
            bc = api.score(chosen[best], 'conf', 0, 16)
            diff = _mean([b - p for b, p in zip(bc, pc)])
            if diff > 0:
                return {'submitted': True, 'successor': chosen[best], 'outcome': 'confirmed', 'n_candidates': len(chosen)}
            return {'submitted': False, 'successor': None, 'outcome': 'not_confirmed', 'n_candidates': len(chosen)}
        return {'submitted': False, 'successor': None, 'outcome': 'insufficient_budget', 'n_candidates': len(chosen)}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'error', 'n_candidates': 0}
