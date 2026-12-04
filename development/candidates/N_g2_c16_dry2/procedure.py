import math
import random

def _mean(xs):
    return sum(xs) / len(xs) if xs else float('-inf')

def research(g, api):
    parent = api.parent()
    cands = [parent] + [api.jitter(parent, 0.2) for _ in range(8)]
    seen = {i: [] for i in range(len(cands))}
    alive = list(range(len(cands)))
    start = 0
    stage_n = 20
    stage1_rank = None
    while len(alive) > 1:
        left = api.budget()['left']
        if len(alive) * stage_n > left:
            break
        for i in alive:
            seen[i].extend(api.score(cands[i], 'main', start, start + stage_n))
        start += stage_n
        ranked = sorted(alive, key=lambda i: -_mean(seen[i]))
        if stage1_rank is None:
            stage1_rank = ranked[:]
        alive = ranked[:max(1, len(ranked) // 2)]
        stage_n = stage_n * 2
    if stage1_rank is None:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_RUN', 'n_candidates': len(cands)}
    evaluated = [i for i in range(len(cands)) if seen[i]]
    best = max(evaluated, key=lambda i: _mean(seen[i]))
    half = max(1, len(stage1_rank) // 2)
    if best not in stage1_rank[:half]:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(cands)}
    if best == 0:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_IMPROVEMENT', 'n_candidates': len(cands)}
    if api.budget()['left'] < 60:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CONF_BUDGET', 'n_candidates': len(cands)}
    conf_c = api.score(cands[best], 'conf', 0, 30)
    conf_p = api.score(parent, 'conf', 0, 30)
    if _mean(conf_c) > _mean(conf_p):
        return {'submitted': True, 'successor': cands[best], 'outcome': 'PROMOTED', 'n_candidates': len(cands)}
    return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(cands)}
