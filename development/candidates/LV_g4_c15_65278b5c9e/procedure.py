def research(g, api):
    parent = api.parent()
    margin = 0.01
    n = 0
    best = None
    best_mean = -1e9
    try:
        for i in range(g):
            if api.budget()['left'] < 30 + 80:
                break
            c = api.jitter(parent, 0.2)
            n += 1
            u = api.score(c, 'main', 0, 30)
            m = sum(u) / len(u)
            if m > best_mean:
                best, best_mean = c, m
        if best is None:
            return {'submitted': False, 'successor': None, 'outcome': 'no_candidate', 'n_candidates': n}
        cs = api.score(best, 'conf', 0, 40)
        ps = api.score(parent, 'conf', 0, 40)
        gain = sum(cs) / len(cs) - sum(ps) / len(ps)
        frac = sum(1 for a, b in zip(cs, ps) if a > b) / len(cs)
        if gain > margin and frac >= 0.5:
            return {'submitted': True, 'successor': best, 'outcome': 'promoted', 'n_candidates': n}
        return {'submitted': False, 'successor': None, 'outcome': 'not_confirmed', 'n_candidates': n}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_exhausted', 'n_candidates': n}
