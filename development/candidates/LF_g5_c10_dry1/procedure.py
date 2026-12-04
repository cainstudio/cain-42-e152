import random

def _mean(xs):
    return sum(xs) / len(xs) if xs else float('-inf')

def research(g, api):
    rng = random.Random(g)
    parent = api.parent()
    diag_n = 20
    screen_n = 30
    conf_n = 40
    accept_margin = 0.01
    n_cands = 8

    def left():
        return api.budget()['left']

    cands = []
    if left() > diag_n:
        d = api.diagnose(parent, 'main', diag_n)
        cands += list(api.targeted(d['id'], parent))
    while len(cands) < n_cands:
        cands.append(api.jitter(parent, 0.2, genes=True, p_gene=0.35))
    cands = cands[:n_cands]
    rng.shuffle(cands)

    screened = []
    for c in cands:
        if left() < screen_n:
            break
        u = api.score(c, 'main', 0, screen_n)
        screened.append((_mean(u), c))

    if not screened:
        return {'submitted': False, 'successor': None, 'outcome': 'no_budget', 'n_candidates': len(cands)}

    screened.sort(key=lambda t: -t[0])
    best = screened[0][1]

    if left() < 2 * conf_n:
        return {'submitted': False, 'successor': None, 'outcome': 'reject_budget', 'n_candidates': len(cands)}

    pu1 = api.score(parent, 'conf', 0, conf_n)
    bu1 = api.score(best, 'conf', 0, conf_n)
    if _mean(bu1) - _mean(pu1) <= accept_margin:
        return {'submitted': False, 'successor': None, 'outcome': 'reject_block1', 'n_candidates': len(cands)}

    if left() < 2 * conf_n:
        return {'submitted': False, 'successor': None, 'outcome': 'reject_budget2', 'n_candidates': len(cands)}

    pu2 = api.score(parent, 'conf', conf_n, 2 * conf_n)
    bu2 = api.score(best, 'conf', conf_n, 2 * conf_n)
    gain1 = _mean(bu1) - _mean(pu1)
    gain2 = _mean(bu2) - _mean(pu2)
    pooled = _mean(bu1 + bu2) - _mean(pu1 + pu2)

    if pooled > accept_margin and gain1 > 0 and gain2 > 0:
        return {'submitted': True, 'successor': best, 'outcome': 'accept', 'n_candidates': len(cands)}

    return {'submitted': False, 'successor': None, 'outcome': 'reject_pooled', 'n_candidates': len(cands)}
