import math
def research(g, api):
    parent = api.parent()
    left = api.budget()['left']
    K = 6
    accept_margin = 0.0
    conf_n = min(60, left // 4)
    if conf_n < 4:
        return {'submitted': False, 'successor': None, 'outcome': 'no_budget', 'n_candidates': 0}
    main_n = (left - 2 * conf_n) // (K + 1)
    if main_n < 2:
        return {'submitted': False, 'successor': None, 'outcome': 'no_budget', 'n_candidates': 0}
    cands = [api.jitter(parent, 0.1) for _ in range(K)]
    pm = api.score(parent, 'main', 0, main_n)
    pmean = sum(pm) / len(pm)
    best, best_gain = None, 0.0
    for c in cands:
        s = api.score(c, 'main', 0, main_n)
        g2 = sum(s) / len(s) - pmean
        if g2 > best_gain:
            best, best_gain = c, g2
    if best is None:
        return {'submitted': False, 'successor': None, 'outcome': 'no_improvement', 'n_candidates': K}
    pc = api.score(parent, 'conf', 0, conf_n)
    bc = api.score(best, 'conf', 0, conf_n)
    diffs = [b - p for b, p in zip(bc, pc)]
    h = conf_n // 2
    gain = sum(diffs) / conf_n
    half_ok = sum(diffs[:h]) > 0 and sum(diffs[h:]) > 0
    sub = gain > accept_margin and half_ok
    return {'submitted': bool(sub), 'successor': best if sub else None, 'outcome': 'submitted' if sub else 'rejected_confirmation', 'n_candidates': K}
