import math
import statistics


def _mean_se(xs):
    n = len(xs)
    if n == 0:
        return 0.0, float('inf')
    if n == 1:
        return xs[0], float('inf')
    return statistics.mean(xs), statistics.stdev(xs) / math.sqrt(n)


def research(g, api):
    short_n = 20
    conf_n = 60
    try:
        parent = api.parent()
        left = api.budget()['left']
        n_cand = max(2, min(12, (left - 200) // 40))
        p_short = api.score(parent, 'diag', 0, short_n)
        p_mean = statistics.mean(p_short)
        scored = []
        for _ in range(n_cand):
            c = api.jitter(parent, 0.15)
            s = api.score(c, 'diag', 0, short_n)
            scored.append((statistics.mean(s) - p_mean, c))
        scored.sort(key=lambda t: -t[0])
        best = scored[0][1]
        pc = api.score(parent, 'conf', 0, conf_n)
        bc = api.score(best, 'conf', 0, conf_n)
        diffs = [b - p for b, p in zip(bc, pc)]
        m, se = _mean_se(diffs)
        if m > 0 and m > 1.645 * se:
            return {'submitted': True, 'successor': best, 'outcome': 'confirmed', 'n_candidates': n_cand}
        if m > 0 and m > 0.5 * 1.645 * se:
            pc2 = api.score(parent, 'conf', conf_n, 2 * conf_n)
            bc2 = api.score(best, 'conf', conf_n, 2 * conf_n)
            diffs2 = diffs + [b - p for b, p in zip(bc2, pc2)]
            m2, se2 = _mean_se(diffs2)
            if m2 > 0 and m2 > 1.645 * se2:
                return {'submitted': True, 'successor': best, 'outcome': 'confirmed_extended', 'n_candidates': n_cand}
        return {'submitted': False, 'successor': None, 'outcome': 'no_confirmed_improvement', 'n_candidates': n_cand}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_or_error', 'n_candidates': 0}
