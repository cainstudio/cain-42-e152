import math
import statistics

def research(g, api):
    parent = api.parent()
    margin = 0.0
    def cost_ok(k):
        return api.budget()['left'] >= k
    if not cost_ok(40):
        return {'submitted': False, 'successor': None, 'outcome': 'no_budget', 'n_candidates': 0}
    cands = [api.jitter(parent, 0.2, True, 0.35) for _ in range(8)]
    n1 = 20
    pdiag = api.score(parent, 'diag', 0, n1)
    best, best_gain = None, -1e18
    for c in cands:
        if not cost_ok(n1):
            break
        cu = api.score(c, 'diag', 0, n1)
        d = [a - b for a, b in zip(cu, pdiag)]
        gain = sum(d) / len(d)
        if gain > best_gain:
            best, best_gain = c, gain
    if best is None or best_gain <= 0:
        return {'submitted': False, 'successor': None, 'outcome': 'no_gain', 'n_candidates': len(cands)}
    n2 = 30
    if not cost_ok(2 * n2):
        return {'submitted': False, 'successor': None, 'outcome': 'budget_exhausted_confirm', 'n_candidates': len(cands)}
    pc = api.score(parent, 'conf', 0, n2)
    cc = api.score(best, 'conf', 0, n2)
    d = [a - b for a, b in zip(cc, pc)]
    m = sum(d) / len(d)
    var = statistics.variance(d) if len(d) > 1 else 0.0
    se = math.sqrt(var / len(d)) if var > 0 else 0.0
    if m - se > margin:
        return {'submitted': True, 'successor': best, 'outcome': 'accepted', 'n_candidates': len(cands)}
    return {'submitted': False, 'successor': None, 'outcome': 'gate_rejected', 'n_candidates': len(cands)}
