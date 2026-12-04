import math
import statistics
import random

def research(g, api):
    parent = api.parent()
    def left():
        return api.budget()['left']
    conf_n = 40
    accept_margin = 0.0
    margin = 0.02
    diag_n = 20
    try:
        d = api.diagnose(parent, 'main', diag_n)
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_DIAGNOSIS', 'n_candidates': 0}
    cands = []
    try:
        cands = list(api.targeted(d['id'], parent))
    except Exception:
        cands = []
    k = 0
    while len(cands) < 8 and left() > 200 and k < 20:
        cands.append(api.jitter(parent, 0.1, True, 0.35))
        k += 1
    n_cands = len(cands)
    if n_cands == 0:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    scored = []
    for c in cands:
        if left() < 10:
            break
        try:
            u = api.score(c, 'main', 0, 10)
        except Exception:
            break
        scored.append((statistics.mean(u), c))
    if not scored:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_BUDGET', 'n_candidates': n_cands}
    scored.sort(key=lambda t: -t[0])
    finalists = [c for _, c in scored[:3]]
    best = finalists[0]
    best_mean = -1e18
    for c in finalists:
        if left() < 20:
            break
        try:
            u = api.score(c, 'main', 0, 30)
        except Exception:
            break
        m = statistics.mean(u)
        if m > best_mean:
            best_mean = m
            best = c
    if left() < 2 * conf_n + 10:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_BUDGET_CONFIRM', 'n_candidates': n_cands}
    h = conf_n // 2
    try:
        pa = api.score(parent, 'conf', 0, h)
        pb = api.score(best, 'conf', 0, h)
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'CONF_ERROR', 'n_candidates': n_cands}
    diffs_a = [b - a for a, b in zip(pa, pb)]
    mean_a = statistics.mean(diffs_a) if diffs_a else -1.0
    if mean_a < accept_margin - margin:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': n_cands}
    try:
        pa2 = api.score(parent, 'conf', h, conf_n)
        pb2 = api.score(best, 'conf', h, conf_n)
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'CONF_ERROR', 'n_candidates': n_cands}
    diffs = diffs_a + [b - a for a, b in zip(pa2, pb2)]
    full_mean = statistics.mean(diffs) if diffs else -1.0
    if full_mean > accept_margin:
        return {'submitted': True, 'successor': best, 'outcome': 'PROMOTED', 'n_candidates': n_cands}
    return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': n_cands}
