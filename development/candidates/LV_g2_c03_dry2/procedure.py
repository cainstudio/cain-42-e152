import math, random

def _greedy_diverse(api, parent, n_prop, sigma, p_gene, targeted):
    m = 3 * n_prop
    pool = [api.jitter(parent, sigma, genes=True, p_gene=p_gene) for _ in range(m)]
    chosen = []
    for t in targeted:
        if len(chosen) < n_prop:
            chosen.append(t)
    while len(chosen) < n_prop and pool:
        best_i, best_key = 0, None
        for i, c in enumerate(pool):
            md = min(api.dist(c, s) for s in chosen) if chosen else 0.0
            key = (md, random.random())
            if best_key is None or key > best_key:
                best_i, best_key = i, key
        chosen.append(pool.pop(best_i))
    return chosen

def _mean(xs):
    return sum(xs) / len(xs) if xs else -math.inf

def research(g, api):
    parent = api.parent()
    n_prop, sigma, p_gene, k = 8, 0.1, 0.35, 20
    try:
        targeted = []
        b = api.budget()
        if b['left'] > 4 * k:
            d = api.diagnose(parent, 'diag', min(20, b['left'] // 8))
            if d:
                targeted = list(api.targeted(d['id'], parent) or [])
        props = _greedy_diverse(api, parent, n_prop, sigma, p_gene, targeted)
        base = _mean(api.score(parent, 'main', 0, k))
        scored = []
        for c in props:
            if api.budget()['left'] < k:
                break
            scored.append((_mean(api.score(c, 'main', 0, k)), c))
        if not scored or max(s for s, _ in scored) <= base:
            return {'submitted': False, 'successor': None, 'outcome': 'no_screen_gain', 'n_candidates': len(props)}
        scored.sort(key=lambda t: t[0], reverse=True)
        best = scored[0][1]
        m = min(api.budget()['left'], 2 * k)
        if m < 2:
            return {'submitted': False, 'successor': None, 'outcome': 'no_confirm_budget', 'n_candidates': len(props)}
        conf_best = _mean(api.score(best, 'conf', 0, m))
        conf_par = _mean(api.score(parent, 'conf', 0, m))
        if conf_best > conf_par:
            return {'submitted': True, 'successor': best, 'outcome': 'confirmed', 'n_candidates': len(props)}
        return {'submitted': False, 'successor': None, 'outcome': 'conf_rejected', 'n_candidates': len(props)}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_exceeded', 'n_candidates': 0}
