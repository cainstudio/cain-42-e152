import math
import statistics

def research(g, api):
    d = {'main_n': 20, 'conf_n': 30, 'n_cand': 8, 'sigma': 0.2, 'accept_margin': 0.01}
    if isinstance(g, dict):
        d.update(g)
    parent = api.parent()
    need = (d['n_cand'] + 1) * d['main_n'] + 2 * d['conf_n']
    if api.budget()['left'] < need:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_BUDGET', 'n_candidates': 0}
    cands = [api.jitter(parent, d['sigma']) for _ in range(d['n_cand'])]
    pm = api.score(parent, 'main', 0, d['main_n'])
    best = None
    bestv = sum(pm) / len(pm)
    for c in cands:
        s = api.score(c, 'main', 0, d['main_n'])
        m = sum(s) / len(s)
        if m > bestv:
            best = c
            bestv = m
    if best is None:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_IMPROVEMENT', 'n_candidates': len(cands)}
    pc = api.score(parent, 'conf', 0, d['conf_n'])
    bc = api.score(best, 'conf', 0, d['conf_n'])
    diffs = [x - y for x, y in zip(bc, pc)]
    gain = sum(diffs) / len(diffs)
    se = (statistics.pstdev(diffs) / math.sqrt(len(diffs))) if len(diffs) > 1 else 0.0
    sub = gain > d['accept_margin'] and gain > se
    return {'submitted': sub, 'successor': best if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(cands)}
