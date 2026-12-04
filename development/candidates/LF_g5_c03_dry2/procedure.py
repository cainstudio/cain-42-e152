import math
import statistics

def research(g, api):
    parent = api.parent()
    diag = None
    try:
        if g['diag_n'] > 0:
            diag = api.diagnose(parent, 'diag', g['diag_n'])
        n_t = int(round(g['n_prop'] * g['frac_targeted'])) if diag else 0
        props = list(api.targeted(diag['id'])[:n_t]) if n_t else []
        tries = 0
        while len(props) < g['n_prop'] and tries < 20 * max(1, g['n_prop']):
            tries += 1
            c = api.jitter(parent, g['sigma'], genes=True, p_gene=g['p_gene'])
            if g['diversity'] and any(api.dist(c, q) < g['diversity'] for q in props):
                continue
            props.append(c)
        cands = props + ([parent] if g['preserve_parent'] else [])
        if not cands:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
        alive = list(range(len(cands)))
        scores = {i: [] for i in range(len(cands))}
        stages = (g['s1'], g['s2'], g['s3'])
        keep = (g['keep1'], g['keep2'], 0.0)
        pidx = len(cands) - 1 if g['preserve_parent'] else None
        for k, n in enumerate(stages):
            n = max(1, int(n))
            for i in alive:
                scores[i] += api.score(cands[i], 'main', len(scores[i]), len(scores[i]) + n)
            means = {i: sum(scores[i]) / len(scores[i]) for i in alive if scores[i]}
            alive = [i for i in alive if i in means]
            if not alive:
                return {'submitted': False, 'successor': None, 'outcome': 'NO_SCORES', 'n_candidates': len(props)}
            if k == 0 and g['early_abort'] > 0:
                if pidx is not None:
                    ref = means[pidx]
                else:
                    ps = api.score(parent, 'main', 0, n)
                    ref = sum(ps) / len(ps) if ps else 0.0
                others = [v for i, v in means.items() if i != pidx]
                if not others or max(others) < ref + g['early_abort']:
                    return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
            nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
            alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        best = alive[0]
        if pidx is not None and best == pidx:
            return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
        conf_n = max(1, int(g['conf_n']))
        pc = api.score(parent, 'conf', 0, conf_n)
        bc = api.score(cands[best], 'conf', 0, conf_n)
        d = [b - p for b, p in zip(bc, pc)]
        n_d = len(d)
        gain = sum(d) / n_d if n_d else 0.0
        sd = statistics.pstdev(d) if n_d > 1 else 0.0
        lcb = gain - sd / math.sqrt(n_d) if n_d else -1.0
        h = n_d // 2
        halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
        sub = lcb > g['accept_margin'] and halves_ok
        return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    except Exception as e:
        return {'submitted': False, 'successor': None, 'outcome': 'ABORTED_ERROR', 'n_candidates': 0}
