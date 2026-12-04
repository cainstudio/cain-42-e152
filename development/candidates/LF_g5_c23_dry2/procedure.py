import math
import statistics

def _num(g, k, default):
    v = g.get(k, default)
    try:
        return v if v is not None else default
    except Exception:
        return default

def research(g, api):
    parent = api.parent()
    diag_n = int(_num(g, 'diag_n', 0))
    diag = api.diagnose(parent, 'diag', diag_n) if diag_n > 0 else None
    n_prop = max(0, int(_num(g, 'n_prop', 4)))
    frac = float(_num(g, 'frac_targeted', 0.0))
    n_t = int(round(n_prop * frac)) if diag else 0
    props = []
    if diag and n_t > 0:
        try:
            props = list(api.targeted(diag['id']) or [])[:n_t]
        except Exception:
            props = []
    sigma = float(_num(g, 'sigma', 0.1))
    p_gene = float(_num(g, 'p_gene', 0.35))
    diversity = float(_num(g, 'diversity', 0.0))
    tries = 0
    while len(props) < n_prop and tries < 20 * max(1, n_prop):
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if diversity > 0 and any(api.dist(c, q) < diversity for q in props):
            continue
        props.append(c)
    preserve = bool(_num(g, 'preserve_parent', False))
    cands = props + ([parent] if preserve else [])
    if not cands:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = [int(_num(g, 's1', 4)), int(_num(g, 's2', 8)), int(_num(g, 's3', 16))]
    keep = [float(_num(g, 'keep1', 0.5)), float(_num(g, 'keep2', 0.5))]
    early_abort = float(_num(g, 'early_abort', 0.0))
    prev = 0
    for k, n0 in enumerate(stages):
        n = max(n0, prev)
        if n <= 0:
            continue
        for i in alive:
            have = len(scores[i])
            if n > have:
                scores[i] += list(api.score(cands[i], 'main', have, n))
        prev = n
        means = {i: (sum(scores[i]) / len(scores[i]) if scores[i] else -math.inf) for i in alive}
        if k == 0 and early_abort > 0 and alive:
            if pidx is not None and pidx in means:
                ref = means[pidx]
                others = [means[i] for i in alive if i != pidx]
            else:
                ps = list(api.score(parent, 'main', 0, n))
                ref = (sum(ps) / len(ps)) if ps else -math.inf
                others = list(means.values())
            if others and max(others) < ref + early_abort:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        if k == len(stages) - 1:
            nk = 1
        else:
            nk = max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    if not alive:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    conf_n = int(_num(g, 'conf_n', 0))
    if conf_n <= 0:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    pc = list(api.score(parent, 'conf', 0, conf_n))
    bc = list(api.score(cands[best], 'conf', 0, conf_n))
    d = [b - p for b, p in zip(bc, pc)]
    n = len(d)
    if n == 0:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    gain = sum(d) / n
    sd = statistics.stdev(d) if n > 1 else 0.0
    lcb = gain - 1.0 * sd / math.sqrt(n)
    h = n // 2
    halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
    accept_margin = float(_num(g, 'accept_margin', 0.0))
    sub = lcb > accept_margin and halves_ok
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
