def research(g, api):
    import math, statistics
    parent = api.parent()
    conf_n = 30
    main_n = 20
    accept_margin = 0.005
    left = api.budget()['left']
    if left < 2 * conf_n + 2 * main_n:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_too_small', 'n_candidates': 0}
    cands = []
    try:
        dg = api.diagnose(parent, 'diag', 15)
        cands.extend(api.targeted(dg['id'], parent) or [])
    except Exception:
        pass
    for _ in range(6):
        cands.append(api.jitter(parent, 0.1))
    cands = cands[:8]
    scored = []
    for c in cands:
        if api.budget()['left'] < 2 * conf_n + main_n:
            break
        u = api.score(c, 'main', 0, main_n)
        if u:
            scored.append((sum(u) / len(u), c))
    if not scored:
        return {'submitted': False, 'successor': None, 'outcome': 'no_candidates', 'n_candidates': len(cands)}
    scored.sort(key=lambda t: -t[0])
    best = scored[0][1]
    if api.budget()['left'] < 2 * conf_n:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_before_confirm', 'n_candidates': len(cands)}
    pc = api.score(parent, 'conf', 0, conf_n)
    bc = api.score(best, 'conf', 0, conf_n)
    n = min(len(pc), len(bc))
    d = [bc[j] - pc[j] for j in range(n)]
    if n < 2:
        return {'submitted': False, 'successor': None, 'outcome': 'too_few_conf', 'n_candidates': len(cands)}
    gain = sum(d) / n
    sd = max(statistics.stdev(d), 1e-6)
    t = gain / (sd / math.sqrt(n))
    sub = gain > accept_margin and t > 1.7
    return {'submitted': sub, 'successor': best if sub else None, 'outcome': 'promoted' if sub else 'no_promotion', 'n_candidates': len(cands)}
