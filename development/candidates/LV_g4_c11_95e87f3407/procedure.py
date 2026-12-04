import statistics
def research(g, api):
    parent = api.parent()
    n_main = 20
    conf_n = 40
    accept_margin = 0.01
    cands = [api.jitter(parent, 0.1) for _ in range(8)]
    if api.budget()['left'] < 8 * n_main + 2 * conf_n:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_low', 'n_candidates': 0}
    scored = []
    for c in cands:
        u = api.score(c, 'main', 0, n_main)
        scored.append((statistics.mean(u), c))
    scored.sort(key=lambda t: t[0], reverse=True)
    best = scored[0][1]
    h = conf_n // 2
    bc = api.score(best, 'conf', 0, conf_n)
    pc = api.score(parent, 'conf', 0, conf_n)
    gain = statistics.mean(bc) - statistics.mean(pc)
    g1 = statistics.mean(bc[:h]) - statistics.mean(pc[:h])
    g2 = statistics.mean(bc[h:]) - statistics.mean(pc[h:])
    if gain > accept_margin and g1 > 0 and g2 > 0:
        return {'submitted': True, 'successor': best, 'outcome': 'accepted', 'n_candidates': len(cands)}
    return {'submitted': False, 'successor': None, 'outcome': 'rejected', 'n_candidates': len(cands)}
