import math
import random

def _mean(x):
    return sum(x) / len(x) if x else -1e9

def research(g, api):
    parent = api.parent()
    left = api.budget()['left']
    conf_n = max(10, min(40, left // 10))
    reserve = 2 * conf_n + 2
    diag_n = min(20, max(5, left // 20))
    cands = [parent]
    try:
        d = api.diagnose(parent, 'main', diag_n)
        cands += list(api.targeted(d['id'], parent))
    except Exception:
        pass
    for _ in range(12):
        cands.append(api.jitter(parent, 0.15))
    results = {i: [] for i in range(len(cands))}
    alive = list(range(len(cands)))
    start, step = 0, 8
    while len(alive) > 1:
        left = api.budget()['left']
        if left - len(alive) * step < reserve:
            break
        for i in alive:
            results[i] += api.score(cands[i], 'main', start, start + step)
        start += step
        alive.sort(key=lambda i: -_mean(results[i]))
        alive = alive[:max(1, len(alive) // 2)]
    best = alive[0]
    if best == 0 or api.budget()['left'] < 2 * conf_n:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATE', 'n_candidates': len(cands)}
    pc = api.score(parent, 'conf', 0, conf_n)
    bc = api.score(cands[best], 'conf', 0, conf_n)
    diffs = [b - p for b, p in zip(bc, pc)]
    gain = sum(diffs) / len(diffs)
    var = sum((x - gain) ** 2 for x in diffs) / max(1, len(diffs) - 1)
    se = math.sqrt(var / len(diffs))
    sub = gain > 0.01 and gain > 1.645 * se
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(cands)}
