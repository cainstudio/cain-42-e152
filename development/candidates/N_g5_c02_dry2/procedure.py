import math
import random
import statistics

def _lcb(scores, z):
    n = len(scores)
    if n == 0:
        return -1e18
    m = sum(scores) / n
    se = statistics.stdev(scores) / math.sqrt(n) if n > 1 else 0.0
    return m - z * se

def research(g, api):
    z = 0.5
    parent = api.parent()
    cands = [parent]
    cands += list(api.targeted(api.diagnose(parent, 'main', 16)['id'], parent))[:4]
    while len(cands) < 12:
        cands.append(api.jitter(parent, 0.2))
    scores = {i: [] for i in range(len(cands))}
    alive = list(range(len(cands)))
    start, batch = 0, 8
    while len(alive) > 1 and api.budget()['left'] >= len(alive) * batch:
        for i in alive:
            scores[i] += list(api.score(cands[i], 'main', start, start + batch))
        start += batch
        ranked = sorted(alive, key=lambda i: (-_lcb(scores[i], z), i))
        alive = ranked[:max(1, len(ranked) // 2)]
    best = alive[0]
    if best == 0:
        return {'submitted': False, 'successor': None, 'outcome': 'parent_kept', 'n_candidates': len(cands)}
    k = min(32, api.budget()['left'] // 2)
    if k < 4:
        return {'submitted': False, 'successor': None, 'outcome': 'no_confirm_budget', 'n_candidates': len(cands)}
    cb = list(api.score(cands[best], 'conf', 0, k))
    cp = list(api.score(parent, 'conf', 0, k))
    d = [a - b for a, b in zip(cb, cp)]
    if _lcb(d, 1.0) > 0:
        return {'submitted': True, 'successor': cands[best], 'outcome': 'promoted', 'n_candidates': len(cands)}
    return {'submitted': False, 'successor': None, 'outcome': 'confirm_failed', 'n_candidates': len(cands)}
