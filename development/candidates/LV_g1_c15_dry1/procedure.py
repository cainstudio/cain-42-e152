def research(g, api):
    import math
    import statistics
    margin = 0.01
    z = 1.645
    parent = api.parent()
    try:
        d = api.diagnose(parent, 'main', 24)
        cands = [parent] + list(api.targeted(d['id'], parent))[:6]
        for _ in range(6):
            cands.append(api.jitter(parent, 0.1))
        cands = cands[:10]
        chunk = 6
        alive = list(range(len(cands)))
        sums = [[] for _ in cands]
        pos = 0
        while len(alive) > 2 and api.budget()['left'] >= len(alive) * chunk:
            for i in alive:
                sums[i] += list(api.score(cands[i], 'main', pos, pos + chunk))
            pos += chunk
            alive.sort(key=lambda i: -statistics.mean(sums[i]))
            alive = alive[:max(2, len(alive) // 2)]
        if pos == 0:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_SCREEN', 'n_candidates': len(cands)}
        n = 30
        if api.budget()['left'] < 2 * n:
            return {'submitted': False, 'successor': None, 'outcome': 'INSUFFICIENT_BUDGET', 'n_candidates': len(cands)}
        top = alive[0]
        a = list(api.score(cands[top], 'conf', 0, n))
        b = list(api.score(parent, 'conf', 0, n))
        diffs = [x - y for x, y in zip(a, b)]
        m = statistics.mean(diffs)
        se = statistics.stdev(diffs) / math.sqrt(len(diffs))
        if m > margin + z * se:
            return {'submitted': True, 'successor': cands[top], 'outcome': 'CONFIRMED', 'n_candidates': len(cands)}
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(cands)}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_EXCEEDED_OR_ERROR', 'n_candidates': 0}
