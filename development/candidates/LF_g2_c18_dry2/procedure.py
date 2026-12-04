import math
import statistics

def research(g, api):
    parent = api.parent()
    n_main = 8
    n_search = 12
    conf_n = 8
    z = 1.0
    accept_margin = 0.0
    cands = [api.jitter(parent, 0.3) for _ in range(n_search)]
    try:
        pm = api.score(parent, 'main', 0, n_main)
        base = sum(pm) / n_main
        gains = []
        for c in cands:
            cm = api.score(c, 'main', 0, n_main)
            gains.append(sum(cm) / n_main - base)
        best = max(range(len(cands)), key=lambda i: gains[i])
        if gains[best] <= 0:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_IMPROVEMENT', 'n_candidates': len(cands)}
        pc = api.score(parent, 'conf', 0, conf_n)
        bc = api.score(cands[best], 'conf', 0, conf_n)
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_OR_ERROR', 'n_candidates': len(cands)}
    d = [bv - pv for bv, pv in zip(bc, pc)]
    m = sum(d) / conf_n
    sdv = statistics.stdev(d) if conf_n > 1 else 0.0
    lcb = m - z * sdv / math.sqrt(conf_n)
    h = len(d) // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    sub = lcb > accept_margin and halves_ok
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(cands)}
