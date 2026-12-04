def research(g, api):
    import math, statistics
    parent = api.parent()
    cands = [parent]
    for _ in range(4):
        cands.append(api.jitter(parent, 0.1))
    try:
        ms = []
        for c in cands:
            u = api.score(c, 'main', 0, 30)
            ms.append(sum(u) / len(u))
        best_i = max(range(len(cands)), key=lambda i: ms[i])
        best = cands[best_i]
        if best_i == 0:
            return {'submitted': False, 'successor': None, 'outcome': 'parent_best', 'n_candidates': len(cands)}
        bc = api.score(best, 'conf', 0, 40)
        pc = api.score(parent, 'conf', 0, 40)
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_exhausted', 'n_candidates': len(cands)}
    diffs = [b - p for b, p in zip(bc, pc)]
    gain = sum(diffs) / len(diffs)
    se = statistics.stdev(diffs) / math.sqrt(len(diffs)) if len(diffs) > 1 else 0.0
    sub = gain > 0.0 + 1.0 * se
    return {'submitted': bool(sub), 'successor': best if sub else None, 'outcome': 'confirmed' if sub else 'not_confirmed', 'n_candidates': len(cands)}
