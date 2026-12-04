import math, random, statistics
def research(g, api):
    parent = api.parent()
    cands = [parent] + [api.jitter(parent, 0.2) for _ in range(7)]
    chunk = 8
    keep = [0.5, 0.5, 0.0]
    scores = [[] for _ in cands]
    alive = list(range(len(cands)))
    start = 0
    for k in range(3):
        if api.budget()['left'] < len(alive) * chunk:
            break
        for i in alive:
            scores[i].extend(api.score(cands[i], 'main', start, start + chunk))
        start += chunk
        means = {i: statistics.mean(scores[i]) for i in alive}
        best = max(means[i] for i in alive)
        pool = [s for i in alive for s in scores[i]]
        sd = statistics.pstdev(pool) if len(pool) > 1 else 0.0
        n = len(scores[alive[0]])
        if k < 2:
            band = [i for i in alive if means[i] >= best - sd / math.sqrt(n)]
            nk = min(len(band), max(2, int(round(len(alive) * keep[k]))))
            alive = sorted(band, key=lambda i: (-means[i], i))[:nk]
        else:
            alive = sorted(alive, key=lambda i: (-means[i], i))[:1]
    if not alive:
        return {'submitted': False, 'successor': None, 'outcome': 'no_survivor', 'n_candidates': len(cands)}
    best_i = alive[0]
    m = len(scores[best_i])
    if best_i == 0 or m == 0 or len(scores[0]) < m:
        return {'submitted': False, 'successor': None, 'outcome': 'no_comparison', 'n_candidates': len(cands)}
    diff = statistics.mean(scores[best_i][:m]) - statistics.mean(scores[0][:m])
    if diff > 0:
        return {'submitted': True, 'successor': cands[best_i], 'outcome': 'promoted', 'n_candidates': len(cands)}
    return {'submitted': False, 'successor': None, 'outcome': 'no_improvement', 'n_candidates': len(cands)}
