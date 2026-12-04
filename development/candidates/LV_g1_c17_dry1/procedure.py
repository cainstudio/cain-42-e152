import math

def _mean_se(d):
    n = len(d)
    if n == 0:
        return 0.0, float('inf')
    mu = sum(d) / n
    if n < 2:
        return mu, float('inf')
    var = sum((x - mu) ** 2 for x in d) / (n - 1)
    return mu, math.sqrt(var / n)

def _run(g, api):
    parent = api.parent()
    n_prop = int(g['n_prop'])
    diag_n = int(g.get('diag_n', 0))
    diag = None
    if diag_n > 0:
        try:
            diag = api.diagnose(parent, 'diag', diag_n)
        except Exception:
            diag = None
    props = []
    if diag:
        n_t = int(round(n_prop * g['frac_targeted']))
        try:
            props = list(api.targeted(diag['id']) or [])[:n_t]
        except Exception:
            props = []
    tries = 0
    while len(props) < n_prop and tries < 20 * max(1, n_prop):
        tries += 1
        c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        if g['diversity'] and any(api.dist(c, q) < g['diversity'] for q in props):
            continue
        props.append(c)
    if not props:
        return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': 0}
    alive = list(range(len(props)))
    sc = {i: [] for i in alive}
    pc_main = []
    n_prev = 0
    for n in g['stages']:
        if n <= n_prev:
            continue
        pc_main += list(api.score(parent, 'main', n_prev, n))
        for i in alive:
            sc[i] += list(api.score(props[i], 'main', n_prev, n))
        n_prev = n
        stat = {}
        for i in alive:
            stat[i] = _mean_se([a - b for a, b in zip(sc[i], pc_main)])
        keep = [i for i in alive if stat[i][0] + g['z'] * stat[i][1] > 0]
        if not keep:
            return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        keep.sort(key=lambda i: (-stat[i][0], i))
        alive = keep[:g['max_alive']]
    if not alive:
        return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
    best = alive[0]
    conf_n = int(g['conf_n'])
    if conf_n <= 0 or api.budget()['left'] < 2 * conf_n:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_RESERVE', 'n_candidates': len(props)}
    pc = list(api.score(parent, 'conf', 0, conf_n))
    bc = list(api.score(props[best], 'conf', 0, conf_n))
    d = [a - b for a, b in zip(bc, pc)]
    mu, se = _mean_se(d)
    sub = bool(d) and (mu - g['z_conf'] * se > g['accept_margin'])
    return {'submitted': sub, 'successor': props[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}

def research(g, api):
    try:
        return _run(g, api)
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'ERROR_ABORT', 'n_candidates': 0}
