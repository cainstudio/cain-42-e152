import math
import statistics

def _gate(gains):
    n = len(gains)
    if n == 0:
        return 0.0, float('inf')
    m = statistics.fmean(gains)
    se = statistics.stdev(gains) / math.sqrt(n) if n > 1 else float('inf')
    return m, se

def research(g, api):
    parent = api.parent()
    left = api.budget()['left']
    diag_n = max(4, min(24, left // 12))
    conf_n = max(8, min(64, left // 6))
    batch = max(4, conf_n // 2)
    base = api.score(parent, 'diag', 0, diag_n)
    base_m = statistics.fmean(base)
    cands = []
    try:
        d = api.diagnose(parent, 'diag', diag_n)
        cands.extend(api.targeted(d['id'], parent) or [])
    except Exception:
        pass
    cands.extend(api.jitter(parent, 0.1, True, 0.35) for _ in range(4))
    scored = []
    for c in cands:
        if api.budget()['left'] < diag_n + 2 * batch:
            break
        s = api.score(c, 'diag', 0, diag_n)
        scored.append((statistics.fmean(s) - base_m, c))
    scored.sort(key=lambda t: -t[0])
    if not scored or scored[0][0] <= 0:
        return {'submitted': False, 'successor': None, 'outcome': 'no_screen_gain', 'n_candidates': len(cands)}
    top = scored[0][1]
    gains = []
    off = 0
    for step in range(2):
        if api.budget()['left'] < 2 * batch:
            break
        pb = api.score(parent, 'conf', off, off + batch)
        cb = api.score(top, 'conf', off, off + batch)
        off += batch
        gains.extend(c - p for p, c in zip(pb, cb))
        m, se = _gate(gains)
        if m + 2 * se < 0:
            break
        if m > 2 * se:
            return {'submitted': True, 'successor': top, 'outcome': 'confirmed', 'n_candidates': len(cands)}
    m, se = _gate(gains)
    if gains and m > 2 * se:
        return {'submitted': True, 'successor': top, 'outcome': 'confirmed', 'n_candidates': len(cands)}
    return {'submitted': False, 'successor': None, 'outcome': 'not_confirmed', 'n_candidates': len(cands)}
