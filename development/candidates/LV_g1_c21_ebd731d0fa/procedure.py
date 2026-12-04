def research(g, api):
    try:
        return run_inner(g, api)
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'ABORTED_ERROR', 'n_candidates': 0}

def run_inner(g, api):
    parent = api.parent()
    n_prop = max(1, int(g['n_prop']))
    props = []
    if g['diag_n'] > 0:
        diag = api.diagnose(parent, 'diag', int(g['diag_n']))
        n_t = int(round(n_prop * g['frac_targeted']))
        if n_t > 0:
            props = list(api.targeted(diag['id']))[:n_t]
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
        if g['diversity'] and any(api.dist(c, q) < g['diversity'] for q in props):
            continue
        props.append(c)
    if not props:
        return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
    cands = props + ([parent] if g['preserve_parent'] else [])
    pidx = len(cands) - 1 if g['preserve_parent'] else None
    scores = {i: [] for i in range(len(cands))}
    alive = list(range(len(cands)))
    targets = [int(g['s1']), int(g['s2']), int(g['s3'])]
    keep = [g['keep1'], g['keep2']]
    for k, t in enumerate(targets):
        for i in alive:
            if t > len(scores[i]):
                scores[i] += list(api.score(cands[i], 'main', len(scores[i]), t))
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive if scores[i]}
        if not means:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_SCORES', 'n_candidates': len(props)}
        if k == 0 and g['early_abort'] > 0:
            if pidx is not None:
                ref = means.get(pidx)
            else:
                ps = api.score(parent, 'main', 0, t)
                ref = sum(ps) / len(ps) if ps else None
            others = [v for i, v in means.items() if i != pidx]
            if others and ref is not None and max(others) < ref + g['early_abort']:
                return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(means.keys(), key=lambda i: (-means[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
    n_conf = int(g['conf_n'])
    block = max(4, n_conf // 4)
    diffs = []
    pos = 0
    while pos < n_conf:
        end = min(n_conf, pos + block)
        pc = api.score(parent, 'conf', pos, end)
        bc = api.score(cands[best], 'conf', pos, end)
        diffs.extend(b - p for b, p in zip(bc, pc))
        pos = end
        if len(diffs) < 2:
            continue
        m_run = sum(diffs) / len(diffs)
        se_run = statistics.stdev(diffs) / math.sqrt(len(diffs))
        if m_run + 2.0 * se_run < g['accept_margin']:
            break
    if len(diffs) < 2:
        return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    m = sum(diffs) / len(diffs)
    se = statistics.stdev(diffs) / math.sqrt(len(diffs))
    sub = m > g['accept_margin'] and m - 1.0 * se > 0.0
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
