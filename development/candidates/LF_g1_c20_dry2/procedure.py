import math, random, statistics

def research(g, api):
    rng = random.Random(0)
    parent = api.parent()
    accept_margin = 0.0
    conf_n = 40
    n_cand = 8
    cands = []
    try:
        for _ in range(n_cand):
            cands.append(api.jitter(parent, 0.2))
        screen = []
        for c in cands:
            u = api.score(c, 'diag', 0, 20)
            screen.append((statistics.mean(u), c))
        screen.sort(key=lambda t: -t[0])
        top = screen[0][1]
        pc = api.score(parent, 'conf', 0, conf_n)
        bc = api.score(top, 'conf', 0, conf_n)
        m = min(len(pc), len(bc))
        d = [bc[j] - pc[j] for j in range(m)]
        gain = statistics.mean(d)
        se = statistics.stdev(d) / math.sqrt(m) if m > 1 else float('inf')
        sub = gain > accept_margin and gain - se > 0
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_exhausted', 'n_candidates': len(cands)}
    if sub:
        return {'submitted': True, 'successor': top, 'outcome': 'promoted', 'n_candidates': len(cands)}
    return {'submitted': False, 'successor': None, 'outcome': 'not_significant', 'n_candidates': len(cands)}
