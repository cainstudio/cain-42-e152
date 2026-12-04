import math, random, statistics
def research(g, api):
    g = dict(g) if g else {}
    screen_n = g.get('screen_n', 20)
    n_cand = g.get('n_cand', 8)
    conf_n = g.get('conf_n', 40)
    z_conf = g.get('z_conf', 1.0)
    accept_margin = g.get('accept_margin', 0.0)
    jitter = g.get('jitter', 0.2)
    parent = api.parent()
    left = api.budget()['left']
    need = n_cand * screen_n + 2 * conf_n
    if left < need:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_too_small', 'n_candidates': 0}
    cands = [api.jitter(parent, jitter) for _ in range(n_cand)]
    scores = []
    for c in cands:
        u = api.score(c, 'main', 0, screen_n)
        scores.append(sum(u) / len(u))
    best = cands[max(range(len(cands)), key=lambda i: scores[i])]
    pc = api.score(parent, 'conf', 0, conf_n)
    bc = api.score(best, 'conf', 0, conf_n)
    d = [b - p for b, p in zip(bc, pc)]
    m = sum(d) / len(d)
    se = statistics.stdev(d) / math.sqrt(len(d)) if len(d) > 1 else float('inf')
    sub = m - z_conf * se > accept_margin
    return {'submitted': bool(sub), 'successor': best if sub else None, 'outcome': 'promoted' if sub else 'rejected', 'n_candidates': len(cands)}
