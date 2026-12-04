import math
import statistics

def _mean(xs):
    return sum(xs) / len(xs) if xs else float('-inf')

def research(g, api):
    parent = api.parent()
    accept_margin = 0.0
    cands = [api.jitter(parent, 0.2) for _ in range(8)]
    scores = {i: [] for i in range(len(cands))}
    alive = list(range(len(cands)))
    k = 8
    while len(alive) > 1 and api.budget()['left'] >= k * len(alive):
        for i in alive:
            start = len(scores[i])
            scores[i] += api.score(cands[i], 'diag', start, start + k)
        alive.sort(key=lambda i: -_mean(scores[i]))
        alive = alive[:max(1, len(alive) // 2)]
        k *= 2
    best = cands[alive[0]]
    n = min(40, api.budget()['left'] // 2)
    if n < 5:
        return {'submitted': False, 'successor': None, 'outcome': 'no_budget', 'n_candidates': len(cands)}
    s = api.score(best, 'conf', 0, n)
    p = api.score(parent, 'conf', 0, n)
    d = [a - b for a, b in zip(s, p)]
    if len(d) < 2:
        return {'submitted': False, 'successor': None, 'outcome': 'too_few_samples', 'n_candidates': len(cands)}
    md = sum(d) / len(d)
    se = statistics.stdev(d) / math.sqrt(len(d))
    if md > accept_margin + se:
        return {'submitted': True, 'successor': best, 'outcome': 'accepted', 'n_candidates': len(cands)}
    return {'submitted': False, 'successor': None, 'outcome': 'rejected', 'n_candidates': len(cands)}
