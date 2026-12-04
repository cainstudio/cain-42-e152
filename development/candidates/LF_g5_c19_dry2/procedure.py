import math, random, statistics

def _mean(x):
    return sum(x) / len(x) if x else float('-inf')

def _se(d):
    n = len(d)
    return statistics.stdev(d) / math.sqrt(n) if n > 1 else float('inf')

def research(g, api):
    parent = api.parent()
    left = api.budget()['left']
    screen_n = max(10, min(60, left // 8))
    cands = []
    try:
        diag = api.diagnose(parent, 'main', min(20, screen_n))
        cands.extend(api.targeted(diag['id'], parent) or [])
    except Exception:
        pass
    cands += [api.jitter(parent, 0.1) for _ in range(6)]
    best, bestv = None, float('-inf')
    for c in cands:
        if api.budget()['left'] < screen_n:
            break
        v = _mean(api.score(c, 'main', 0, screen_n))
        if v > bestv:
            best, bestv = c, v
    if best is None:
        return {'submitted': False, 'successor': None, 'outcome': 'no_candidate', 'n_candidates': len(cands)}
    conf_n = max(10, min(40, api.budget()['left'] // 4))
    d = []
    try:
        pc = list(api.score(parent, 'conf', 0, conf_n))
        bc = list(api.score(best, 'conf', 0, conf_n))
        m = min(len(pc), len(bc))
        d = [bc[i] - pc[i] for i in range(m)]
        step = max(5, conf_n // 2)
        start = m
        while api.budget()['left'] >= step and start < 10 * conf_n:
            pn = list(api.score(parent, 'conf', start, start + step))
            bn = list(api.score(best, 'conf', start, start + step))
            k = min(len(pn), len(bn))
            if k == 0:
                break
            d += [bn[i] - pn[i] for i in range(k)]
            start += k
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_stop', 'n_candidates': len(cands)}
    n = len(d)
    if n < 4:
        return {'submitted': False, 'successor': None, 'outcome': 'too_few_paired', 'n_candidates': len(cands)}
    mu, se = _mean(d), _se(d)
    half = n // 2
    sign_ok = _mean(d[:half]) > 0 and _mean(d[half:]) > 0
    z, accept_margin = 1.645, 0.0
    ok = sign_ok and (mu - z * se > accept_margin)
    return {'submitted': bool(ok), 'successor': best if ok else None, 'outcome': 'accepted' if ok else 'rejected', 'n_candidates': len(cands)}
