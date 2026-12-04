import math, statistics
def research(g, api):
    parent = api.parent()
    k = 1.0
    margin = 0.0
    n_cand = 8
    screen_n = 10
    conf_n = 20
    cands = [api.jitter(parent, 0.1) for _ in range(n_cand)]
    need = len(cands) * screen_n + screen_n + 2 * conf_n
    if api.budget()['left'] < need:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_too_small', 'n_candidates': len(cands)}
    best, best_m = None, -1e18
    for c in cands:
        s = api.score(c, 'diag', 0, screen_n)
        m = sum(s) / len(s)
        if m > best_m:
            best, best_m = c, m
    if best is None:
        return {'submitted': False, 'successor': None, 'outcome': 'no_candidate', 'n_candidates': len(cands)}
    p_conf = api.score(parent, 'conf', 0, conf_n)
    c_conf = api.score(best, 'conf', 0, conf_n)
    d = [y - x for x, y in zip(p_conf, c_conf)]
    gain = sum(d) / len(d)
    se = statistics.stdev(d) / math.sqrt(len(d)) if len(d) > 1 else float('inf')
    sub = gain > margin and gain > k * se
    outcome = 'submitted' if sub else 'rejected_gain_%.4f_se_%.4f' % (gain, se)
    return {'submitted': bool(sub), 'successor': best if sub else None, 'outcome': outcome, 'n_candidates': len(cands)}
