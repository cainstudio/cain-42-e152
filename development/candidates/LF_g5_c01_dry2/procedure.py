def research(g, api):
    def gp(k, d):
        try:
            v = g.get(k, d)
            return d if v is None else v
        except Exception:
            return d
    def mean(xs):
        return (sum(xs) / len(xs)) if xs else float('-inf')
    try:
        parent = api.parent()
        n_prop = max(1, int(gp('n_prop', 8)))
        sigma = float(gp('sigma', 0.1))
        p_gene = float(gp('p_gene', 0.35))
        diversity = float(gp('diversity', 0.0))
        frac_t = float(gp('frac_targeted', 0.0))
        diag_n = int(gp('diag_n', 0))
        conf_n = max(2, int(gp('conf_n', 16)))
        props = []
        if diag_n > 0 and frac_t > 0:
            try:
                diag = api.diagnose(parent, 'diag', diag_n)
                n_t = int(round(n_prop * frac_t))
                tg = api.targeted(diag['id']) or []
                props = list(tg[:n_t])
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
                too_close = False
                for q in props:
                    try:
                        if api.dist(c, q) < diversity:
                            too_close = True
                            break
                    except Exception:
                        pass
                if too_close:
                    continue
            props.append(c)
        preserve = bool(gp('preserve_parent', True))
        cands = props + ([parent] if preserve else [])
        if not cands:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
        pidx = len(cands) - 1 if preserve else None
        alive = list(range(len(cands)))
        scores = {i: [] for i in alive}
        stages = (int(gp('s1', 4)), int(gp('s2', 8)), int(gp('s3', 16)))
        keep = (float(gp('keep1', 0.5)), float(gp('keep2', 0.5)))
        reserve = 2 * conf_n
        early = float(gp('early_abort', 0.0))
        for k, n in enumerate(stages):
            if not alive:
                break
            left = api.budget()['left']
            need = len(alive) * n
            if left - need < reserve:
                n = max(0, (left - reserve) // max(1, len(alive)))
                if n <= 0:
                    break
            for i in alive:
                start = len(scores[i])
                scores[i] += list(api.score(cands[i], 'main', start, start + n))
            means = {i: mean(scores[i]) for i in alive}
            if k == 0 and early > 0:
                if pidx is not None:
                    ref = means[pidx]
                else:
                    ps = api.score(parent, 'main', 0, stages[0])
                    ref = mean(list(ps))
                others = [v for i, v in means.items() if i != pidx]
                if others and max(others) < ref + early:
                    return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
            if k == len(stages) - 1:
                nk = 1
            else:
                nk = max(1, int(round(len(alive) * keep[min(k, 1)])))
            alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        if not alive:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_SCREEN', 'n_candidates': len(props)}
        best = alive[0]
        if pidx is not None and best == pidx:
            return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
        pc = list(api.score(parent, 'conf', 0, conf_n))
        bc = list(api.score(cands[best], 'conf', 0, conf_n))
        d = [b - p for b, p in zip(bc, pc)]
        if not d:
            return {'submitted': False, 'successor': None, 'outcome': 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
        gain = sum(d) / len(d)
        h = len(d) // 2
        halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
        margin = float(gp('accept_margin', 0.0))
        sub = gain > margin and halves_ok
        return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    except Exception as e:
        return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_EXHAUSTED' if 'Budget' in str(type(e)) else 'GUARDED_ABORT', 'n_candidates': 0}
