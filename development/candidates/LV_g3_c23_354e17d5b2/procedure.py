import math
import random
import statistics

def _paired_stats(a, b):
    d = [x - y for x, y in zip(a, b)]
    n = len(d)
    if n == 0:
        return 0.0, float('inf')
    m = sum(d) / n
    if n < 2:
        return m, float('inf')
    s = statistics.stdev(d)
    return m, s / math.sqrt(n)

def research(g, api):
    parent = api.parent()
    budget = api.budget()
    accept_margin = 0.0
    rng = random.Random(0)
    n_screen = min(40, max(4, budget['left'] // 20))
    parent_main = api.score(parent, 'main', 0, n_screen)
    base_mean = sum(parent_main) / len(parent_main)
    candidates = []
    diag_n = min(20, max(4, budget['left'] // 40))
    try:
        diag = api.diagnose(parent, 'diag', diag_n)
        for cfg in api.targeted(diag['id'], parent):
            candidates.append(cfg)
    except Exception:
        pass
    for _ in range(12):
        candidates.append(api.jitter(parent, 0.15, genes=True, p_gene=0.35))
    scored = []
    for cfg in candidates:
        b = api.budget()
        if b['left'] < n_screen + 8:
            break
        try:
            u = api.score(cfg, 'main', 0, n_screen)
        except Exception:
            break
        scored.append((sum(u) / len(u), cfg))
    scored.sort(key=lambda t: -t[0])
    survivors = [c for m, c in scored[:4] if m - base_mean > accept_margin]
    best = None
    best_gain = accept_margin
    for cfg in survivors:
        b = api.budget()
        half = max(2, min(20, b['left'] // 8))
        if b['left'] < 2 * half + 2:
            break
        try:
            c1 = api.score(parent, 'conf', 0, half)
            s1 = api.score(cfg, 'conf', 0, half)
        except Exception:
            break
        g1 = sum(s - p for s, p in zip(s1, c1)) / half
        if g1 <= accept_margin:
            continue
        b = api.budget()
        if b['left'] < 2 * half:
            break
        try:
            c2 = api.score(parent, 'conf', half, 2 * half)
            s2 = api.score(cfg, 'conf', half, 2 * half)
        except Exception:
            break
        diffs_mean, se = _paired_stats(list(s1) + list(s2), list(c1) + list(c2))
        if diffs_mean - se > accept_margin and diffs_mean > best_gain:
            best = cfg
            best_gain = diffs_mean
    if best is None:
        return {'submitted': False, 'successor': None, 'outcome': 'no_confirmed_improvement', 'n_candidates': len(candidates)}
    return {'submitted': True, 'successor': best, 'outcome': 'confirmed', 'n_candidates': len(candidates)}
