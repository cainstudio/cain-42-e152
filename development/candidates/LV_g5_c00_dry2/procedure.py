def research(g, api):
    parent = api.parent()
    cands = [parent] + [api.jitter(parent, 0.2) for _ in range(8)]
    left = api.budget()['left']
    n = max(4, min(16, left // 40))
    means = []
    for c in cands:
        u = api.score(c, 'main', 0, n)
        means.append(sum(u) / len(u))
    pidx = 0
    order = sorted(range(len(cands)), key=lambda i: (-means[i], 0 if i == pidx else 1, i))
    best = order[0]
    if best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'parent_kept', 'n_candidates': len(cands)}
    conf_b = api.score(cands[best], 'conf', 0, n)
    conf_p = api.score(parent, 'conf', 0, n)
    if sum(conf_b) > sum(conf_p):
        return {'submitted': True, 'successor': cands[best], 'outcome': 'promoted', 'n_candidates': len(cands)}
    return {'submitted': False, 'successor': None, 'outcome': 'confirm_failed', 'n_candidates': len(cands)}
