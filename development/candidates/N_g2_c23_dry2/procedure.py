def research(g, api):
    import math, statistics
    try:
        parent = api.parent()
        left = api.budget()['left']
        k = 10
        n = max(1, min(20, left // (4 * k + 10)))
        cands = [parent] + [api.jitter(parent, 0.1) for _ in range(k)]
        scores = {}
        for i, c in enumerate(cands):
            s = api.score(c, 'main', 0, n)
            scores[i] = sum(s) / len(s)
        best_i = max(range(1, len(cands)), key=lambda i: scores[i])
        if scores[best_i] <= scores[0]:
            return {'submitted': False, 'successor': None, 'outcome': 'no_improvement', 'n_candidates': len(cands)}
        best = cands[best_i]
        m = min(40, api.budget()['left'] // 2)
        if m < 5:
            return {'submitted': False, 'successor': None, 'outcome': 'budget_low', 'n_candidates': len(cands)}
        bc = api.score(best, 'conf', 0, m)
        pc = api.score(parent, 'conf', 0, m)
        m = min(len(bc), len(pc))
        diffs = [bc[j] - pc[j] for j in range(m)]
        mean = sum(diffs) / m
        sd = max(statistics.stdev(diffs), 1e-9)
        z_thresh = 1.645
        accept_margin = 0.0
        sub = mean > accept_margin and mean / (sd / math.sqrt(m)) > z_thresh
        if sub:
            return {'submitted': True, 'successor': best, 'outcome': 'accepted', 'n_candidates': len(cands)}
        return {'submitted': False, 'successor': None, 'outcome': 'not_significant', 'n_candidates': len(cands)}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'error', 'n_candidates': 0}
