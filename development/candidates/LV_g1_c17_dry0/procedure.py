import math

def research(g, api):
    parent = api.parent()
    diag = api.diagnose(parent, 'diag', g['diag_n']) if g['diag_n'] > 0 else None
    n_t = int(round(g['n_prop'] * g['frac_targeted'])) if diag else 0
    props = api.targeted(diag['id'])[:n_t] if n_t else []
    tries = 0
    while len(props) < g['n_prop'] and tries < 20 * g['n_prop']:
        tries += 1
        c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        if g['diversity'] and any(api.dist(c, q) < g['diversity'] for q in props):
            continue
        props.append(c)
    alive = list(range(len(props)))
    sc = {i: [] for i in alive}
    pc_main = []
    n_prev = 0
    stat = {}
    for n in g['stages']:
        if n <= n_prev:
            continue
        pc_main += api.score(parent, 'main', n_prev, n)
        for i in alive:
            sc[i] += api.score(props[i], 'main', n_prev, n)
        n_prev = n
        stat = {}
        for i in alive:
            d = [a - b for a, b in zip(sc[i], pc_main)]
            mu = sum(d) / len(d)
            var = sum((x - mu) ** 2 for x in d) / max(1, len(d) - 1)
            stat[i] = (mu, math.sqrt(var / len(d)))
        keep = [i for i in alive if stat[i][0] + g['z'] * stat[i][1] > 0]
        if not keep:
            return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        keep.sort(key=lambda i: (-stat[i][0], i))
        alive = keep[:g['max_alive']]
    if not alive:
        return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
    best = alive[0]
    if api.budget()['left'] < 2 * g['conf_n']:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_RESERVE', 'n_candidates': len(props)}
    pc = api.score(parent, 'conf', 0, g['conf_n'])
    bc = api.score(props[best], 'conf', 0, g['conf_n'])
    d = [a - b for a, b in zip(bc, pc)]
    mu = sum(d) / len(d)
    se = math.sqrt(sum((x - mu) ** 2 for x in d) / max(1, len(d) - 1) / len(d))
    sub = mu - g['z_conf'] * se > g['accept_margin']
    return {'submitted': sub, 'successor': props[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
