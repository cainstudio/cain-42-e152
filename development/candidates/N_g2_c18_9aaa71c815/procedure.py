import math
import statistics

def paired_gain(pc, bc):
    d = [b - p for p, b in zip(pc, bc)]
    n = len(d)
    if n < 2:
        return 0.0, float('inf')
    return statistics.mean(d), statistics.stdev(d) / math.sqrt(n)

def research(g, api):
    parent = api.parent()
    accept_margin = 0.0
    try:
        diag = api.diagnose(parent, 'main', 30)
        cands = list(api.targeted(diag['id'], parent))[:8]
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'diag_budget_exhausted', 'n_candidates': 0}
    pool_cands = [parent] + cands
    means = []
    for c in pool_cands:
        try:
            u = api.score(c, 'diag', 0, 30)
        except Exception:
            break
        means.append((statistics.mean(u), c))
    if len(means) < 2:
        return {'submitted': False, 'successor': None, 'outcome': 'no_screen', 'n_candidates': len(means)}
    challenger = max(means[1:], key=lambda t: t[0])[1]
    try:
        pc = api.score(parent, 'conf', 0, 40)
        bc = api.score(challenger, 'conf', 0, 40)
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'conf_budget_exhausted', 'n_candidates': len(means)}
    gain, se = paired_gain(pc, bc)
    if gain > accept_margin + 1.0 * se:
        return {'submitted': True, 'successor': challenger, 'outcome': 'paired_gain_%.4f' % gain, 'n_candidates': len(means)}
    return {'submitted': False, 'successor': None, 'outcome': 'no_significant_gain', 'n_candidates': len(means)}

def run(api):
    return research(None, api)
