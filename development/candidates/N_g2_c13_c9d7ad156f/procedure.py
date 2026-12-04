import math
import statistics

def research(g, api):
    n_conf = g.get('n_conf', 20)
    n_cand = g.get('n_cand', 6)
    margin = g.get('accept_margin', 0.0)
    parent = api.parent()
    cands = []
    try:
        diag = api.diagnose(parent, 'main', 10)
        cands = list(api.targeted(diag['id'], parent))
    except Exception:
        cands = []
    while len(cands) < n_cand:
        cands.append(api.jitter(parent, 0.1))
    cands = cands[:n_cand]
    best = None
    best_gain = 0.0
    evaluated = 0
    for c in cands:
        if api.budget()['left'] < 2 * n_conf:
            break
        try:
            bc = api.score(c, 'conf', 0, n_conf)
            pc = api.score(parent, 'conf', 0, n_conf)
        except Exception:
            break
        evaluated += 1
        d = [b - p for b, p in zip(bc, pc)]
        m = statistics.mean(d)
        se = statistics.stdev(d) / math.sqrt(len(d)) if len(d) > 1 else math.inf
        if (m - margin) > se and m > best_gain:
            best, best_gain = c, m
    if best is None:
        return {'submitted': False, 'successor': None, 'outcome': 'no_promotion', 'n_candidates': evaluated}
    return {'submitted': True, 'successor': best, 'outcome': 'promoted', 'n_candidates': evaluated}
