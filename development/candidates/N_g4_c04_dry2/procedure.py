def research(g, api):
    import random
    d = {'sigma': 0.3, 'diversity': 0.05, 'n_screen': 30, 'n_conf': 60, 'n_cand': 12}
    gg = dict(d)
    if isinstance(g, dict):
        gg.update(g)
    g = gg
    fail = lambda o: {'submitted': False, 'successor': None, 'outcome': o, 'n_candidates': 0}
    parent = api.parent()
    n = g['n_screen']
    if api.budget()['left'] < n * 2 + g['n_conf'] * 2:
        return fail('insufficient_budget')
    base = api.score(parent, 'main', 0, n)
    mb = sum(base) / len(base)
    cands = []
    for i in range(g['n_cand']):
        s = g['sigma'] if i % 2 == 0 else g['sigma'] / 2
        c = api.jitter(parent, s)
        if api.dist(c, parent) < g['diversity']:
            continue
        cands.append(c)
    if not cands:
        return fail('no_candidates')
    best, bm = None, -1e18
    for c in cands:
        if api.budget()['left'] < n + g['n_conf'] * 2:
            break
        u = api.score(c, 'main', 0, n)
        m = sum(u) / len(u)
        if m > bm:
            bm, best = m, c
    if best is None or bm <= mb:
        return fail('no_improvement')
    if api.budget()['left'] < g['n_conf'] * 2:
        return fail('no_budget_for_confirmation')
    pc = api.score(parent, 'conf', 0, g['n_conf'])
    cc = api.score(best, 'conf', 0, g['n_conf'])
    if sum(cc) / len(cc) > sum(pc) / len(pc):
        return {'submitted': True, 'successor': best, 'outcome': 'promoted', 'n_candidates': len(cands)}
    return {'submitted': False, 'successor': None, 'outcome': 'confirmation_failed', 'n_candidates': len(cands)}
