import math, random, statistics
def _mean(x):
    x = list(x)
    return sum(x) / len(x) if x else 0.0
def research(g, api):
    parent = api.parent()
    margin = 0.0
    n_stage = 20
    conf_n = 30
    rng = random.Random(0)
    alive = [api.jitter(parent, 0.3) for _ in range(8)]
    start = 0
    try:
        while len(alive) > 2:
            if api.budget()['left'] < n_stage * (len(alive) + 1):
                break
            pbase = api.score(parent, 'main', start, start + n_stage)
            gains = []
            for c in alive:
                s = api.score(c, 'main', start, start + n_stage)
                gains.append(_mean([a - b for a, b in zip(s, pbase)]))
            order = sorted(range(len(alive)), key=lambda i: -gains[i])
            keep = max(2, len(alive) // 2)
            alive = [alive[i] for i in order[:keep]]
            start += n_stage
        if not alive or api.budget()['left'] < conf_n * (min(2, len(alive)) + 1):
            return {'submitted': False, 'successor': None, 'outcome': 'no_confirmation_budget', 'n_candidates': len(alive)}
        pc = api.score(parent, 'conf', 0, conf_n)
        best, best_gain = None, -math.inf
        for c in alive[:2]:
            s = api.score(c, 'conf', 0, conf_n)
            g2 = _mean([a - b for a, b in zip(s, pc)])
            if g2 > best_gain:
                best, best_gain = c, g2
        if best is not None and best_gain > margin:
            return {'submitted': True, 'successor': best, 'outcome': 'confirmed_gain', 'n_candidates': len(alive)}
        return {'submitted': False, 'successor': None, 'outcome': 'no_confirmed_gain', 'n_candidates': len(alive)}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_exceeded_or_error', 'n_candidates': len(alive)}
