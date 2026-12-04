import random
def research(g, api=None):
    if api is None:
        api = g
    rng = random.Random(0)
    parent = api.parent()
    d_min = 0.15
    diag = api.diagnose(parent, 'diag', 16)
    props = list(api.targeted(diag['id'], parent))
    cands = []
    for p in props:
        if api.dist(p, parent) >= d_min and all(api.dist(p, q) >= d_min for q in cands):
            cands.append(p)
    tries = 0
    while len(cands) < 12 and tries < 200:
        tries += 1
        c = api.jitter(parent, 0.2, genes=True, p_gene=0.35)
        if api.dist(c, parent) < d_min:
            continue
        if any(api.dist(c, q) < d_min for q in cands):
            continue
        cands.append(c)
    n = 24
    scored = []
    for c in [parent] + cands:
        u = api.score(c, 'main', 0, n)
        scored.append((sum(u) / len(u), c))
    scored.sort(key=lambda t: -t[0])
    best_score, best = scored[0]
    if best is parent:
        return {'submitted': False, 'successor': None, 'outcome': 'no_improvement', 'n_candidates': len(cands)}
    if api.budget()['left'] < 2 * n:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_low', 'n_candidates': len(cands)}
    pu = api.score(parent, 'conf', 0, n)
    cu = api.score(best, 'conf', 0, n)
    if sum(cu) / len(cu) > sum(pu) / len(pu):
        return {'submitted': True, 'successor': best, 'outcome': 'promoted', 'n_candidates': len(cands)}
    return {'submitted': False, 'successor': None, 'outcome': 'not_confirmed', 'n_candidates': len(cands)}
