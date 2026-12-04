import math
import statistics

def research(g, api):
    accept_margin = 0.01
    conf_n = 60
    screen_n = 40
    parent = api.parent()
    if api.budget()['left'] < 300:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_BUDGET', 'n_candidates': 0}
    d = api.diagnose(parent, 'diag', 40)
    cands = list(api.targeted(d['id'], parent))
    for _ in range(8):
        cands.append(api.jitter(parent, 0.1))
    pbase = api.score(parent, 'main', 0, screen_n)
    pmean = statistics.mean(pbase)
    best = None
    best_gain = -1e9
    for c in cands:
        if api.budget()['left'] < 2 * conf_n + screen_n:
            break
        s = api.score(c, 'main', 0, screen_n)
        g2 = statistics.mean(s) - pmean
        if g2 > best_gain:
            best = c
            best_gain = g2
    if best is None or best_gain <= 0:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATE', 'n_candidates': len(cands)}
    if api.budget()['left'] < 2 * conf_n:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRM_BUDGET', 'n_candidates': len(cands)}
    bc = api.score(best, 'conf', 0, conf_n)
    pc = api.score(parent, 'conf', 0, conf_n)
    diffs = [x - y for x, y in zip(bc, pc)]
    gain = statistics.mean(diffs)
    se = statistics.stdev(diffs) / math.sqrt(conf_n)
    if gain - se > accept_margin:
        return {'submitted': True, 'successor': best, 'outcome': 'PROMOTED', 'n_candidates': len(cands)}
    return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(cands)}
