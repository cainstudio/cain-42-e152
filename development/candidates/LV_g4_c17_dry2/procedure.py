def research(api, g):
    parent = api.parent()
    n_props = g.get('n_props', 8)
    diversity = g.get('diversity', 0)
    props = []
    tries = 0
    while len(props) < n_props and tries < 200:
        tries += 1
        c = api.jitter(parent, g.get('sigma', 0.2))
        if diversity and any(api.dist(c, q) < diversity for q in props + [parent]):
            continue
        props.append(c)
    k = g.get('n_eval', 20)
    if api.budget()['left'] < k * (len(props) + 3):
        return {'submitted': False, 'successor': None, 'outcome': 'budget_short', 'n_candidates': len(props)}
    pa = api.score(parent, 'main', 0, k)
    pm = sum(pa) / len(pa)
    best, best_m = None, pm
    for c in props:
        s = api.score(c, 'main', 0, k)
        m = sum(s) / len(s)
        if m > best_m:
            best, best_m = c, m
    if best is None:
        return {'submitted': False, 'successor': None, 'outcome': 'no_improvement', 'n_candidates': len(props)}
    cs = api.score(best, 'conf', 0, k)
    cp = api.score(parent, 'conf', 0, k)
    if sum(cs) > sum(cp):
        return {'submitted': True, 'successor': best, 'outcome': 'promoted', 'n_candidates': len(props)}
    return {'submitted': False, 'successor': None, 'outcome': 'conf_rejected', 'n_candidates': len(props)}
