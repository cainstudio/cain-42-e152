import math
import statistics

def research(g, api):
    z = g.get('z', 1.645)
    margin = g.get('accept_margin', 0.0)
    n_cand = g.get('n_cand', 8)
    sigma = g.get('sigma', 0.2)
    screen_n = g.get('screen_n', 20)
    conf_n = g.get('conf_n', 30)
    parent = api.parent()
    cands = [api.jitter(parent, sigma) for _ in range(n_cand)]
    best = None
    best_mean = -1e18
    for c in cands:
        try:
            u = api.score(c, 'main', 0, screen_n)
        except Exception:
            break
        m = sum(u) / len(u)
        if m > best_mean:
            best, best_mean = c, m
    if best is None:
        return {'submitted': False, 'successor': None, 'outcome': 'no_screen', 'n_candidates': len(cands)}
    try:
        pc = api.score(parent, 'conf', 0, conf_n)
        bc = api.score(best, 'conf', 0, conf_n)
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_exhausted', 'n_candidates': len(cands)}
    d = [b - p for b, p in zip(bc, pc)]
    mean_d = sum(d) / len(d)
    sd_d = statistics.stdev(d) if len(d) > 1 else 0.0
    sub = mean_d > margin and mean_d > z * sd_d / math.sqrt(len(d))
    return {'submitted': bool(sub), 'successor': best if sub else None, 'outcome': 'promoted' if sub else 'rejected', 'n_candidates': len(cands)}
