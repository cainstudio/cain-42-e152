import math, random, statistics

def _mean(xs):
    return sum(xs) / len(xs) if xs else float('-inf')

def research(api, g=None):
    g = dict(g or {})
    n_screen = max(1, int(g.get('screen_n', 20)))
    conf_n = max(2, int(g.get('conf_n', 30)))
    n_cand = max(1, int(g.get('n_cand', 8)))
    margin = float(g.get('accept_margin', 0.0))
    z = float(g.get('z_conf', 1.0))
    sigma = float(g.get('jitter_sigma', 0.2))
    nobudget = {'submitted': False, 'successor': None, 'outcome': 'NO_BUDGET', 'n_candidates': 0}
    try:
        parent = api.parent()
        left = int(api.budget()['left'])
    except Exception:
        return nobudget
    def need(k):
        return n_screen * (k + 2) + 2 * conf_n
    while n_cand >= 1 and left < need(n_cand):
        n_cand -= 1
    if n_cand < 1:
        return nobudget
    try:
        diag = api.diagnose(parent, 'main', n_screen)
        tg = api.targeted(diag['id'], parent) or []
        cands = list(tg)[:n_cand]
    except Exception:
        cands = []
    while len(cands) < n_cand:
        try:
            cands.append(api.jitter(parent, sigma, genes=True, p_gene=0.35))
        except Exception:
            break
    try:
        pm = api.score(parent, 'main', 0, n_screen)
        scored = []
        for c in cands:
            s = api.score(c, 'main', 0, n_screen)
            scored.append((_mean(s), c))
    except Exception:
        return nobudget
    if not scored:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    best_mean, best = max(scored, key=lambda t: t[0])
    if best_mean <= _mean(pm):
        return {'submitted': False, 'successor': None, 'outcome': 'NO_IMPROVEMENT', 'n_candidates': len(cands)}
    try:
        pc = api.score(parent, 'conf', 0, conf_n)
        bc = api.score(best, 'conf', 0, conf_n)
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CONF', 'n_candidates': len(cands)}
    d = [b - p for b, p in zip(bc, pc)]
    n = len(d)
    if n < 2:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CONF', 'n_candidates': len(cands)}
    mu = sum(d) / n
    sd = statistics.stdev(d)
    se = sd / math.sqrt(n)
    lcb = mu - z * se
    sub = lcb > margin
    return {'submitted': sub, 'successor': best if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(cands)}
