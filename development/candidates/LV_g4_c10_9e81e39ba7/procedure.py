import math, statistics
def research(g, api):
    parent = api.parent()
    conf_n = 40
    pool_n = 60
    accept_margin = 0.0
    left = api.budget()['left']
    n_cand = max(1, min(8, (left - 2 * conf_n - pool_n) // pool_n))
    base = api.score(parent, 'main', 0, pool_n)
    base_mean = sum(base) / len(base)
    best, best_mean, n_done = parent, base_mean, 0
    for _ in range(n_cand):
        c = api.jitter(parent, 0.1)
        n_done += 1
        s = api.score(c, 'main', 0, pool_n)
        m = sum(s) / len(s)
        if m > best_mean:
            best, best_mean = c, m
    if best is parent:
        return {'submitted': False, 'successor': None, 'outcome': 'no_candidate', 'n_candidates': n_done}
    bc = api.score(best, 'conf', 0, conf_n)
    pc = api.score(parent, 'conf', 0, conf_n)
    d = [b - p for b, p in zip(bc, pc)]
    gain = sum(d) / len(d)
    se = statistics.stdev(d) / math.sqrt(len(d))
    sub = (gain - 1.0 * se) > accept_margin
    return {'submitted': sub, 'successor': best if sub else None, 'outcome': 'accepted' if sub else 'rejected', 'n_candidates': n_done}
