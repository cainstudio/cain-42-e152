import math
import random
import statistics

def research(g, api):
    parent = api.parent()
    sn = g.get('screen_n', 10)
    cn = g.get('conf_n', 30)
    props = []
    try:
        dg = api.diagnose(parent, 'diag', g.get('diag_n', 10))
        props = list(api.targeted(dg['id'], parent))
    except Exception:
        props = []
    for _ in range(g.get('n_jit', 8)):
        props.append(api.jitter(parent, g.get('sigma', 0.1)))
    left = api.budget()['left']
    avail = left - 2 * cn - sn
    max_props = max(0, int(avail // max(sn, 1)))
    props = props[:max_props]
    if not props:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    ps = api.score(parent, 'diag', 0, sn)
    pmean = sum(ps) / len(ps)
    best, bestgain = None, -1e18
    for c in props:
        s = api.score(c, 'diag', 0, sn)
        gn = sum(s) / len(s) - pmean
        if gn > bestgain:
            best, bestgain = c, gn
    if best is None or bestgain <= 0:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_IMPROVEMENT', 'n_candidates': len(props)}
    pc = api.score(parent, 'conf', 0, cn)
    bc = api.score(best, 'conf', 0, cn)
    d = [b - p for b, p in zip(bc, pc)]
    n = len(d)
    gain = sum(d) / n
    se = (statistics.stdev(d) / math.sqrt(n)) if n > 1 else 0.0
    sub = gain - g.get('z_conf', 1.0) * se > g.get('accept_margin', 0.0)
    return {'submitted': sub, 'successor': best if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
