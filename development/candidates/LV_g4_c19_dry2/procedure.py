import math
import random

def _mean(x):
    return sum(x) / len(x) if x else 0.0

def research(g, api):
    parent = api.parent()
    n = int(g.get('n_screen', 40))
    margin = g.get('accept_margin', 0.0)
    k = int(g.get('n_cand', 8))
    sigma = g.get('sigma', 0.1)
    cands = 0
    try:
        if api.budget()['left'] < 3 * n:
            return {'submitted': False, 'successor': None, 'outcome': 'no_budget', 'n_candidates': 0}
        pc = api.score(parent, 'main', 0, n)
        best, best_gain = None, -1e9
        for _ in range(k):
            if api.budget()['left'] < 3 * n:
                break
            c = api.jitter(parent, sigma)
            cands += 1
            bc = api.score(c, 'main', 0, n)
            gain = _mean(bc) - _mean(pc)
            if gain > best_gain:
                best, best_gain = c, gain
        if best is None:
            return {'submitted': False, 'successor': None, 'outcome': 'no_candidate', 'n_candidates': cands}
        pc2 = api.score(parent, 'conf', 0, n)
        bc2 = api.score(best, 'conf', 0, n)
        d = [b - p for b, p in zip(bc2, pc2)]
        h = len(d) // 2
        gain2 = _mean(d)
        sub = gain2 > margin and sum(d[:h]) > 0 and sum(d[h:]) > 0
        return {'submitted': bool(sub), 'successor': best if sub else None, 'outcome': 'promoted' if sub else 'rejected', 'n_candidates': cands}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_or_error', 'n_candidates': cands}
