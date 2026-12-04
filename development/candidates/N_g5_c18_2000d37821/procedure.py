import math
import statistics

def confirm_gain(diffs, accept_margin):
    n = len(diffs)
    if n < 2:
        return False
    gain = statistics.mean(diffs)
    se = statistics.stdev(diffs) / math.sqrt(n)
    return gain > accept_margin + se

def research(g, api):
    accept_margin = 0.0
    parent = api.parent()
    left = api.budget()['left']
    conf_n = min(40, left // 2)
    if conf_n < 2:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_exhausted', 'n_candidates': 0}
    cand = api.jitter(parent, 0.1)
    p = api.score(parent, 'conf', 0, conf_n)
    c = api.score(cand, 'conf', 0, conf_n)
    diffs = [x - y for x, y in zip(c, p)]
    sub = confirm_gain(diffs, accept_margin)
    return {'submitted': sub, 'successor': cand if sub else None, 'outcome': 'accepted' if sub else 'rejected', 'n_candidates': 1}
