def research(g, api):
    def gk(name, default):
        try:
            v = g.get(name, default)
            return default if v is None else v
        except Exception:
            return default
    def si(x, d):
        try:
            return int(round(float(x)))
        except Exception:
            return d
    def sf(x, d):
        try:
            v = float(x)
            return v if math.isfinite(v) else d
        except Exception:
            return d
    def left():
        try:
            return int(api.budget()['left'])
        except Exception:
            return 0
    def fail(outcome, n=0):
        return {'submitted': False, 'successor': None, 'outcome': outcome, 'n_candidates': n}
    def run_score(cfg, pool, a, b):
        if b <= a or left() < (b - a):
            return None
        try:
            r = [float(v) for v in list(api.score(cfg, pool, a, b))]
        except Exception:
            return None
        if len(r) < (b - a):
            return None
        return r[:(b - a)]
    try:
        parent = api.parent()
        n_prop = max(1, si(gk('n_prop', 8), 8))
        diag_n = si(gk('diag_n', 0), 0)
        frac = sf(gk('frac_targeted', 0.0), 0.0)
        sigma = sf(gk('sigma', 0.1), 0.1)
        p_gene = sf(gk('p_gene', 0.35), 0.35)
        diversity = sf(gk('diversity', 0.0), 0.0)
        preserve = bool(gk('preserve_parent', True))
        s1 = max(1, si(gk('s1', 10), 10))
        s2 = max(s1, si(gk('s2', 30), 30))
        s3 = max(s2, si(gk('s3', 60), 60))
        keep1 = min(1.0, max(0.0, sf(gk('keep1', 0.5), 0.5)))
        keep2 = min(1.0, max(0.0, sf(gk('keep2', 0.5), 0.5)))
        conf_n = max(1, si(gk('conf_n', 20), 20))
        early_abort = sf(gk('early_abort', 0.0), 0.0)
        accept_margin = sf(gk('accept_margin', 0.0), 0.0)
        diag = None
        if diag_n > 0 and left() >= diag_n:
            try:
                diag = api.diagnose(parent, 'diag', diag_n)
            except Exception:
                diag = None
        n_t = int(round(n_prop * frac)) if (diag and isinstance(diag, dict) and 'id' in diag) else 0
        props = []
        if n_t > 0:
            try:
                props = list(api.targeted(diag['id']))[:n_t]
            except Exception:
                props = []
        tries = 0
        while len(props) < n_prop and tries < 20 * n_prop:
            tries += 1
            try:
                c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
            except Exception:
                continue
            if diversity > 0:
                try:
                    if any(api.dist(c, q) < diversity for q in props):
                        continue
                except Exception:
                    pass
            props.append(c)
        cands = props + ([parent] if preserve else [])
        if not cands:
            return fail('NO_SUBMISSION', 0)
        pidx = len(cands) - 1 if preserve else None
        scores = {i: [] for i in range(len(cands))}
        alive = list(range(len(cands)))
        stages = (s1, s2, s3)
        keeps = (keep1, keep2)
        parent_s1 = None
        for k, n in enumerate(stages):
            cost = sum(n - len(scores[i]) for i in alive)
            if left() < cost:
                return fail('BUDGET_STOP', len(props))
            for i in alive:
                need = n - len(scores[i])
                if need > 0:
                    r = run_score(cands[i], 'main', len(scores[i]), n)
                    if r is None:
                        return fail('BUDGET_STOP', len(props))
                    scores[i] += r
            means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
            if k == 0 and early_abort > 0:
                if pidx is None:
                    r = run_score(parent, 'main', 0, n)
                    if r is not None:
                        parent_s1 = sum(r) / n
                    ref = parent_s1
                else:
                    ref = means.get(pidx)
                others = [v for i, v in means.items() if i != pidx]
                if ref is not None and others and max(others) < ref + early_abort:
                    return fail('EARLY_ABORT', len(props))
            nk = max(1, int(round(len(alive) * keeps[k]))) if k < 2 else 1
            alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        best = alive[0]
        if pidx is not None and best == pidx:
            return fail('PARENT_WON_SCREEN', len(props))
        if left() < 2 * conf_n:
            return fail('BUDGET_STOP', len(props))
        pc = run_score(parent, 'conf', 0, conf_n)
        bc = run_score(cands[best], 'conf', 0, conf_n)
        if pc is None or bc is None:
            return fail('BUDGET_STOP', len(props))
        gain = (sum(bc) - sum(pc)) / float(conf_n)
        sub = gain > accept_margin
        return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    except Exception:
        return fail('NO_SUBMISSION', 0)
