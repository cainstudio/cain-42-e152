def research(g, api):
    import math, statistics
    parent = api.parent()
    cands = [api.jitter(parent, 0.1) for _ in range(8)]
    conf_n = 20
    best = None
    best_m = -1e9
    try:
        for c in cands:
            if api.budget()['left'] < 2 * 40 + 2 * conf_n:
                break
            d = [x - y for x, y in zip(api.score(c, 'main', 0, 40), api.score(parent, 'main', 0, 40))]
            m = statistics.mean(d)
            if m > best_m:
                best_m = m
                best = c
        if best is None:
            return {'submitted': False, 'successor': None, 'outcome': 'no_candidate', 'n_candidates': len(cands)}
        d = [x - y for x, y in zip(api.score(best, 'conf', 0, conf_n), api.score(parent, 'conf', 0, conf_n))]
        m = statistics.mean(d)
        s = statistics.stdev(d) if len(d) > 1 else 0.0
        lcb = m - 1.0 * s / math.sqrt(len(d))
        half = len(d) // 2
        halves_ok = statistics.mean(d[:half]) > 0 and statistics.mean(d[half:]) > 0
        accept_margin = 0.0
        if lcb > accept_margin and halves_ok:
            return {'submitted': True, 'successor': best, 'outcome': 'accepted', 'n_candidates': len(cands)}
        return {'submitted': False, 'successor': None, 'outcome': 'rejected', 'n_candidates': len(cands)}
    except Exception as e:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_or_error', 'n_candidates': len(cands)}
