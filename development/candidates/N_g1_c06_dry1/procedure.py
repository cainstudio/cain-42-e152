import math
import random

def lcb_gain(bc, pc, z):
    d = [b - p for b, p in zip(bc, pc)]
    n = len(d)
    if n < 2:
        return sum(d) / max(n, 1)
    m = sum(d) / n
    var = sum((x - m) ** 2 for x in d) / (n - 1)
    return m - z * math.sqrt(var / n)

def research(g, api):
    n_cand = int(g.get('n_cand', 8))
    screen_n = int(g.get('screen_n', 20))
    conf_n = int(g.get('conf_n', 30))
    k_conf = int(g.get('k_conf', 2))
    z = g.get('z_conf', 1.0)
    margin = g.get('accept_margin', 0.0)
    sigma = g.get('sigma', 0.2)
    parent = api.parent()
    cands = []
    try:
        dg = api.diagnose(parent, 'diag', screen_n)
        cands = list(api.targeted(dg['id'], parent))[:n_cand]
    except Exception:
        cands = []
    while len(cands) < n_cand:
        cands.append(api.jitter(parent, sigma, genes=True, p_gene=0.35))
    result = {'submitted': False, 'successor': None, 'outcome': 'no_accept', 'n_candidates': len(cands)}
    try:
        pd = api.score(parent, 'diag', 0, screen_n)
        screened = []
        for c in cands:
            bc = api.score(c, 'diag', 0, screen_n)
            gain = sum(b - p for b, p in zip(bc, pd)) / max(len(pd), 1)
            screened.append((gain, c))
        screened.sort(key=lambda t: t[0], reverse=True)
        pc = api.score(parent, 'conf', 0, conf_n)
        best = None
        for gain, c in screened[:k_conf]:
            if gain <= 0:
                continue
            bc = api.score(c, 'conf', 0, conf_n)
            lcb = lcb_gain(bc, pc, z)
            if lcb > margin and (best is None or lcb > best[0]):
                best = (lcb, c)
        if best is not None:
            result['submitted'] = True
            result['successor'] = best[1]
            result['outcome'] = 'accepted'
    except Exception:
        pass
    return result
