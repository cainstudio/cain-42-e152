import math, random, statistics
def research(g, api):
    random.seed(0)
    parent = api.parent()
    margin = 0.0
    cands = []
    try:
        d = api.diagnose(parent, 'main', 20)
        cands = list(api.targeted(d['id'], parent))
    except Exception:
        cands = []
    cands += [api.jitter(parent, 0.1) for _ in range(4)]
    n_cand = len(cands)
    m = 30
    try:
        pm = api.score(parent, 'main', 0, m)
        pmean = statistics.mean(pm)
        best, bestg = None, -math.inf
        for c in cands:
            if api.budget()['left'] < m:
                break
            s = api.score(c, 'main', 0, m)
            gm = statistics.mean(s) - pmean
            if gm > bestg:
                best, bestg = c, gm
        if best is None or bestg <= 0:
            return {'submitted': False, 'successor': None, 'outcome': 'no_candidate', 'n_candidates': n_cand}
        n = min(40, api.budget()['left'] // 2)
        if n < 2:
            return {'submitted': False, 'successor': None, 'outcome': 'budget', 'n_candidates': n_cand}
        pc = api.score(parent, 'conf', 0, n)
        bc = api.score(best, 'conf', 0, n)
        diffs = [b - p for b, p in zip(bc, pc)]
        gain = statistics.mean(diffs)
        se = statistics.stdev(diffs) / math.sqrt(len(diffs)) if len(diffs) > 1 else math.inf
        sub = (gain - 1.0 * se) > margin
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'exception', 'n_candidates': n_cand}
    return {'submitted': sub, 'successor': best if sub else None, 'outcome': 'confirmed' if sub else 'rejected', 'n_candidates': n_cand}