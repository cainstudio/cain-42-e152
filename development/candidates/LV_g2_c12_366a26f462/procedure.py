def research(g, api):
    import random
    parent = api.parent()
    n_prop = 6
    props = []
    tries = 0
    while len(props) < n_prop and tries < 100:
        tries += 1
        c = api.jitter(parent, 0.2)
        if all(api.dist(c, p) > 1e-9 for p in props):
            props.append(c)
    if len(props) < n_prop:
        draws = [api.jitter(parent, 0.3) for _ in range(4 * n_prop)]
        while len(props) < n_prop and draws:
            best = max(draws, key=lambda c: min([api.dist(c, p) for p in props] or [0.0]))
            draws.remove(best)
            props.append(best)
    def mean(xs):
        return sum(xs) / len(xs) if xs else -1e9
    scored = []
    for c in props:
        if api.budget()['left'] < 40:
            break
        try:
            scored.append((mean(api.score(c, 'main', 0, 20)), c))
        except Exception:
            break
    if not scored:
        return {'submitted': False, 'successor': None, 'outcome': 'no_budget', 'n_candidates': len(props)}
    scored.sort(key=lambda t: -t[0])
    top = scored[0][1]
    if api.budget()['left'] < 40:
        return {'submitted': False, 'successor': None, 'outcome': 'no_budget_confirm', 'n_candidates': len(props)}
    try:
        pc = mean(api.score(parent, 'conf', 0, 20))
        tc = mean(api.score(top, 'conf', 0, 20))
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_exceeded', 'n_candidates': len(props)}
    if tc > pc:
        return {'submitted': True, 'successor': top, 'outcome': 'promoted', 'n_candidates': len(props)}
    return {'submitted': False, 'successor': None, 'outcome': 'no_improvement', 'n_candidates': len(props)}
