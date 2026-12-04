def research(g, api):
    import math, statistics
    parent = api.parent()
    n_diag = g.get('diag_n', 20)
    n_screen = g.get('screen_n', 30)
    conf_n = max(2, g.get('conf_n', 40))
    n_jit = g.get('n_jitter', 12)
    sigma = g.get('sigma', 0.1)
    margin = g.get('accept_margin', 0.0)
    z = g.get('z', 1.0)
    def fail(outcome, n=0):
        return {'submitted': False, 'successor': None, 'outcome': outcome, 'n_candidates': n}
    try:
        d = api.diagnose(parent, 'diag', n_diag)
        props = list(api.targeted(d['id'], parent))
        for _ in range(n_jit):
            props.append(api.jitter(parent, sigma))
        if not props:
            return fail('NO_CANDIDATES', 0)
        pm = api.score(parent, 'main', 0, n_screen)
        pm_mean = sum(pm) / len(pm)
        scores = []
        for c in props:
            cs = api.score(c, 'main', 0, n_screen)
            scores.append(sum(cs) / len(cs) - pm_mean)
        best = max(range(len(props)), key=lambda i: scores[i])
        if scores[best] <= 0:
            return fail('NO_IMPROVEMENT', len(props))
        if api.budget()['left'] < 2 * conf_n:
            return fail('BUDGET_EXHAUSTED_BEFORE_CONFIRM', len(props))
        cand = props[best]
        pc = api.score(parent, 'conf', 0, conf_n)
        bc = api.score(cand, 'conf', 0, conf_n)
        diffs = [b - p for b, p in zip(bc, pc)]
        gain = sum(diffs) / len(diffs)
        se = statistics.pstdev(diffs) / math.sqrt(len(diffs)) if len(diffs) > 1 else 0.0
        sub = gain > margin + z * se
        return {'submitted': sub, 'successor': cand if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    except Exception:
        return fail('BUDGET_EXHAUSTED', 0)
