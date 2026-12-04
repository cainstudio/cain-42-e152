def research(g, api):
    import random
    parent = api.parent()
    base_div = parent.get('diversity', 0.5)
    tries = 20
    best = parent
    try:
        p_scores = api.score(parent, 'main', 0, 20)
        best_mean = sum(p_scores) / len(p_scores)
        for t in range(tries):
            thr = base_div if t < tries // 2 else base_div / 2.0
            cand = api.jitter(best, 0.1)
            if api.dist(cand, best) < thr:
                continue
            c_scores = api.score(cand, 'main', 0, 20)
            c_mean = sum(c_scores) / len(c_scores)
            if c_mean > best_mean:
                best = cand
                best_mean = c_mean
        if best is parent:
            return {'submitted': False, 'successor': None, 'outcome': 'no_improvement', 'n_candidates': tries}
        conf_p = api.score(parent, 'conf', 0, 20)
        conf_c = api.score(best, 'conf', 0, 20)
        if sum(conf_c) > sum(conf_p):
            return {'submitted': True, 'successor': best, 'outcome': 'promoted', 'n_candidates': tries}
        return {'submitted': False, 'successor': None, 'outcome': 'confirmation_failed', 'n_candidates': tries}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_or_error', 'n_candidates': tries}
