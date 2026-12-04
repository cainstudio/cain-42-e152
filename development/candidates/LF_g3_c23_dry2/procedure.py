import math

def _mean(x):
    return sum(x) / len(x) if x else 0.0

def _se(d):
    n = len(d)
    if n < 2:
        return 0.0
    m = _mean(d)
    var = sum((v - m) ** 2 for v in d) / (n - 1)
    return math.sqrt(var / n)

def research(g, api):
    parent = api.parent()
    cands = [parent] + [api.jitter(parent, 0.1) for _ in range(4)]
    best = None
    best_s = -1e18
    try:
        for c in cands:
            if api.budget()['left'] < 100:
                break
            s = _mean(api.score(c, 'main', 0, 20))
            if s > best_s:
                best_s = s
                best = c
        if best is None or best is parent or api.budget()['left'] < 60:
            return {'submitted': False, 'successor': None, 'outcome': 'no_promotion', 'n_candidates': len(cands)}
        dp = api.score(parent, 'conf', 0, 30)
        dc = api.score(best, 'conf', 0, 30)
        d = [x - y for x, y in zip(dc, dp)]
        gain = _mean(d)
        lcb = gain - _se(d)
        if lcb > 0.0:
            return {'submitted': True, 'successor': best, 'outcome': 'promoted', 'n_candidates': len(cands)}
        return {'submitted': False, 'successor': None, 'outcome': 'lcb_not_positive', 'n_candidates': len(cands)}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_or_error', 'n_candidates': len(cands)}
