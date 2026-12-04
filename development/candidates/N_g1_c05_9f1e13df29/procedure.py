import math
import statistics

def research(g, api):
    parent = api.parent()
    left = api.budget()['left']
    n_main = min(40, max(1, left // 6))
    cands = [api.jitter(parent, 0.1) for _ in range(4)]
    best, best_score = None, -1e18
    for c in cands:
        try:
            u = api.score(c, 'main', 0, n_main)
        except Exception:
            break
        m = sum(u) / len(u)
        if m > best_score:
            best, best_score = c, m
    if best is None:
        return {'submitted': False, 'successor': None, 'outcome': 'no_candidates', 'n_candidates': len(cands)}
    left = api.budget()['left']
    n_conf = min(40, left // 2)
    if n_conf < 2:
        return {'submitted': False, 'successor': None, 'outcome': 'no_confirm_budget', 'n_candidates': len(cands)}
    try:
        pc = api.score(parent, 'conf', 0, n_conf)
        bc = api.score(best, 'conf', 0, n_conf)
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_exceeded', 'n_candidates': len(cands)}
    d = [b - p for b, p in zip(bc, pc)]
    gain = sum(d) / len(d)
    se = statistics.stdev(d) / math.sqrt(len(d)) if len(d) > 1 else 0.0
    accept_margin = 0.0
    sub = gain > accept_margin + 1.0 * se
    return {'submitted': sub, 'successor': best if sub else None, 'outcome': 'accepted' if sub else 'rejected', 'n_candidates': len(cands)}
