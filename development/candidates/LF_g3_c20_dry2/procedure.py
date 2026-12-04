def research(g, api):
    parent = api.parent()
    n_prop = 6
    sigma = 0.2
    d = api.diagnose(parent, 'diag', 20)
    targeted = []
    try:
        targeted = list(api.targeted(d['id'], parent))[:n_prop]
    except Exception:
        targeted = []
    k = max(0, n_prop - len(targeted))
    pool = [api.jitter(parent, sigma if i % 2 == 0 else sigma / 2.0) for i in range(3 * k)]
    chosen = []
    while pool and len(chosen) < k:
        def gain(i):
            if not chosen:
                return api.dist(pool[i], parent)
            return min(api.dist(pool[i], c) for c in chosen)
        best = max(range(len(pool)), key=gain)
        chosen.append(pool.pop(best))
    cands = [parent] + targeted + chosen
    n_eval = 10
    means = []
    for c in cands:
        u = api.score(c, 'diag', 0, n_eval)
        means.append(sum(u) / float(len(u)))
    best_i = max(range(len(cands)), key=lambda i: means[i])
    best = cands[best_i]
    if best_i == 0:
        return {'submitted': False, 'successor': None, 'outcome': 'parent_kept', 'n_candidates': len(cands)}
    n_conf = 20
    uc = api.score(best, 'conf', 0, n_conf)
    up = api.score(parent, 'conf', 0, n_conf)
    diff = sum(uc) / float(len(uc)) - sum(up) / float(len(up))
    if diff > 0:
        return {'submitted': True, 'successor': best, 'outcome': 'promoted', 'n_candidates': len(cands)}
    return {'submitted': False, 'successor': None, 'outcome': 'no_confirmed_gain', 'n_candidates': len(cands)}
