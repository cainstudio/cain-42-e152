import math
def research(g, api):
    def gp(k, d):
        try:
            v = g.get(k, d)
            return d if v is None else v
        except Exception:
            return d
    try:
        diag_n = int(gp('diag_n', 0))
        frac = float(gp('frac_targeted', 0.5))
        n_prop = max(1, int(gp('n_prop', 8)))
        sigma = float(gp('sigma', 0.1))
        p_gene = float(gp('p_gene', 0.35))
        div = float(gp('diversity', 0.0))
        pres = bool(gp('preserve_parent', True))
        s1 = max(1, int(gp('s1', 20)))
        s2 = max(1, int(gp('s2', 40)))
        s3 = max(1, int(gp('s3', 40)))
        keep1 = float(gp('keep1', 0.5))
        keep2 = float(gp('keep2', 0.5))
        ea = float(gp('early_abort', 0.0))
        conf_n = max(2, int(gp('conf_n', 40)))
        margin = float(gp('accept_margin', 0.0))
        parent = api.parent()
        diag = None
        if diag_n > 0:
            diag = api.diagnose(parent, 'diag', diag_n)
        n_t = int(round(n_prop * frac)) if diag else 0
        props = []
        if n_t and diag is not None:
            try:
                props = list(api.targeted(diag['id']) or [])[:n_t]
            except Exception:
                props = []
        tries = 0
        while len(props) < n_prop and tries < 20 * n_prop:
            tries += 1
            c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
            if div and any(api.dist(c, q) < div for q in props):
                continue
            props.append(c)
        cands = props + ([parent] if pres else [])
        pidx = len(cands) - 1 if pres else None
        alive = list(range(len(cands)))
        scores = {i: [] for i in alive}
        stages = (s1, s2, s3)
        keep = (keep1, keep2, 0.0)
        parent_s1 = None
        for k, n in enumerate(stages):
            for i in alive:
                need = n - len(scores[i])
                if need > 0:
                    scores[i] += list(api.score(cands[i], 'main', len(scores[i]), n))
            means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
            if k == 0 and ea > 0:
                if pidx is None:
                    parent_s1 = sum(api.score(parent, 'main', 0, n)) / n
                    ref = parent_s1
                else:
                    ref = means[pidx]
                others = [v for i, v in means.items() if i != pidx]
                if others and max(others) < ref + ea:
                    return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
            nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
            alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        best = alive[0]
        if pidx is not None and best == pidx:
            return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
        pc = list(api.score(parent, 'conf', 0, conf_n))
        bc = list(api.score(cands[best], 'conf', 0, conf_n))
        m = min(len(pc), len(bc))
        if m == 0:
            return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
        d = [bc[j] - pc[j] for j in range(m)]
        mu = sum(d) / m
        var = sum((x - mu) ** 2 for x in d) / (m - 1) if m > 1 else 0.0
        se = math.sqrt(var / m)
        sub = mu > margin and mu > se
        return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    except Exception as e:
        if 'BudgetExceeded' in str(type(e)):
            raise
        return {'submitted': False, 'successor': None, 'outcome': 'GUARDED_ERROR', 'n_candidates': 0}
