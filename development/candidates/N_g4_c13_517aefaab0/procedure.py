import math
import statistics

def research(g, api):
    parent = api.parent()
    n_cand = int(g.get('n_candidates', 8))
    sigma = g.get('sigma', 0.2)
    screen_n = int(g.get('screen_n', 20))
    conf_n = int(g.get('conf_n', 40))
    margin = g.get('accept_margin', 0.0)
    z = g.get('z_conf', 1.645)
    try:
        cands = [api.jitter(parent, sigma) for _ in range(n_cand)]
        scored = []
        for c in cands:
            u = api.score(c, 'main', 0, screen_n)
            m = sum(u) / len(u) if u else -1e9
            scored.append((m, c))
        scored.sort(key=lambda t: t[0], reverse=True)
        best = scored[0][1]
        bc = api.score(best, 'conf', 0, conf_n)
        pc = api.score(parent, 'conf', 0, conf_n)
        d = [b - p for b, p in zip(bc, pc)]
        gain = sum(d) / len(d) if d else 0.0
        se = statistics.pstdev(d) / math.sqrt(len(d)) if len(d) > 1 else float('inf')
        sub = gain > margin and gain > z * se
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_or_error', 'n_candidates': n_cand}
    if sub:
        return {'submitted': True, 'successor': best, 'outcome': 'promoted', 'n_candidates': n_cand}
    return {'submitted': False, 'successor': None, 'outcome': 'rejected', 'n_candidates': n_cand}
