import math
import statistics

def _mean(x):
    return sum(x) / len(x) if x else 0.0

def research(g, api):
    g = dict(g) if g else {}
    defaults = {'diag_n': 10, 'screen_n': 20, 'conf_n': 30, 'z_conf': 1.0, 'accept_margin': 0.0, 'n_jit': 6, 'sigma': 0.1}
    for k, v in defaults.items():
        g.setdefault(k, v)
    parent = api.parent()
    try:
        if api.budget()['left'] < g['diag_n'] + g['screen_n'] + 2 * g['conf_n']:
            return {'submitted': False, 'successor': None, 'outcome': 'LOW_BUDGET', 'n_candidates': 0}
        dg = api.diagnose(parent, 'main', g['diag_n'])
        cands = list(api.targeted(dg['id'], parent))
        cands += [api.jitter(parent, g['sigma']) for _ in range(g['n_jit'])]
        pscreen = api.score(parent, 'main', 0, g['screen_n'])
        best, best_gain = None, -1e18
        for c in cands:
            if api.budget()['left'] < g['screen_n'] + 2 * g['conf_n']:
                break
            s = api.score(c, 'main', 0, g['screen_n'])
            gain = _mean([a - b for a, b in zip(s, pscreen)])
            if gain > best_gain:
                best, best_gain = c, gain
        if best is None or best_gain <= 0:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_IMPROVEMENT', 'n_candidates': len(cands)}
        pc = api.score(parent, 'conf', 0, g['conf_n'])
        bc = api.score(best, 'conf', 0, g['conf_n'])
        d = [b - p for b, p in zip(bc, pc)]
        gain = sum(d) / g['conf_n']
        sd = statistics.pstdev(d) if len(d) > 1 else 0.0
        se = sd / math.sqrt(g['conf_n'])
        sub = gain - g['z_conf'] * se > g['accept_margin']
        return {'submitted': sub, 'successor': best if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(cands)}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_OR_ERROR', 'n_candidates': 0}
