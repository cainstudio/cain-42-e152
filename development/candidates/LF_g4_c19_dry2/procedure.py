import math
import statistics

def research(g, api):
    parent = api.parent()
    diag = api.diagnose(parent, 'main', 10)
    cands = list(api.targeted(diag['id'], parent)) + [api.jitter(parent, 0.1) for _ in range(6)]
    cands = [c for c in cands if c != parent][:10]
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'no_candidates', 'n_candidates': 0}
    p_main = api.score(parent, 'main', 0, 20)
    best, best_m = None, statistics.mean(p_main)
    for c in cands:
        if api.budget()['left'] < 60:
            break
        m = statistics.mean(api.score(c, 'main', 0, 20))
        if m > best_m:
            best, best_m = c, m
    if best is None:
        return {'submitted': False, 'successor': None, 'outcome': 'no_improvement', 'n_candidates': len(cands)}
    d = []
    pos = 0
    chunk = 10
    while api.budget()['left'] >= 2 * chunk and pos < 200:
        a = api.score(parent, 'conf', pos, pos + chunk)
        b = api.score(best, 'conf', pos, pos + chunk)
        d += [y - x for x, y in zip(a, b)]
        pos += chunk
    n = len(d)
    if n < 10:
        return {'submitted': False, 'successor': None, 'outcome': 'insufficient_confirmation', 'n_candidates': len(cands)}
    mu = statistics.mean(d)
    sd = statistics.stdev(d)
    lb = mu - 1.645 * sd / math.sqrt(n)
    h = n // 2
    ok = lb > 0.0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    if ok:
        return {'submitted': True, 'successor': best, 'outcome': 'accepted', 'n_candidates': len(cands)}
    return {'submitted': False, 'successor': None, 'outcome': 'rejected', 'n_candidates': len(cands)}
