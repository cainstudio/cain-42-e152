def research(g, api):
    def gv(k, d):
        try:
            v = g.get(k, d)
            return d if v is None else v
        except Exception:
            return d
    try:
        parent = api.parent()
        n_prop = max(1, int(gv('n_prop', 8)))
        sigma = float(gv('sigma', 0.2))
        p_gene = float(gv('p_gene', 0.35))
        div = float(gv('diversity', 0.0))
        diag_n = int(gv('diag_n', 0))
        frac_t = float(gv('frac_targeted', 0.0))
        props = []
        if diag_n > 0:
            diag = api.diagnose(parent, 'diag', diag_n)
            n_t = int(round(n_prop * frac_t))
            if n_t > 0:
                try:
                    props = list(api.targeted(diag['id'])[:n_t])
                except Exception:
                    props = []
        tries = 0
        while len(props) < n_prop and tries < 20 * n_prop:
            tries += 1
            c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
            if div > 0 and any(api.dist(c, q) < div for q in props):
                continue
            props.append(c)
        preserve = bool(gv('preserve_parent', True))
        cands = props + ([parent] if preserve else [])
        if not cands:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
        pidx = len(cands) - 1 if preserve else None
        scores = [[] for _ in cands]
        alive = list(range(len(cands)))
        stages = (int(gv('s1', 20)), int(gv('s2', 60)), int(gv('s3', 120)))
        keep = (float(gv('keep1', 0.5)), float(gv('keep2', 0.5)))
        early = float(gv('early_abort', 0.0))
        for k, n in enumerate(stages):
            for i in alive:
                if len(scores[i]) < n:
                    scores[i] += api.score(cands[i], 'main', len(scores[i]), n)
            means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float('-inf') for i in alive}
            if k == 0 and early > 0 and pidx is not None:
                ref = means[pidx]
                others = [means[i] for i in alive if i != pidx]
                if not others or max(others) < ref + early:
                    return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
            nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
            alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        best = alive[0]
        if pidx is not None and best == pidx:
            return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
        cn = max(1, int(gv('conf_n', 40)))
        margin = float(gv('accept_margin', 0.0))
        pc = api.score(parent, 'conf', 0, cn)
        bc = api.score(cands[best], 'conf', 0, cn)
        gain = (sum(bc) - sum(pc)) / cn
        sub = gain > margin
        return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    except BudgetExceeded:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_EXCEEDED', 'n_candidates': 0}
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'PROCEDURE_ERROR', 'n_candidates': 0}
