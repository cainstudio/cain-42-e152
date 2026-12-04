def research(g, api):
    def safe_score(cfg, pool, start, end):
        try:
            r = api.score(cfg, pool, start, end)
            if r is None:
                return []
            return [float(x) for x in r]
        except Exception:
            return None
    def left():
        try:
            return float(api.budget()['left'])
        except Exception:
            return 0.0
    def close_to_any(c, props, div):
        for q in props:
            try:
                if api.dist(c, q) < div:
                    return True
            except Exception:
                return False
        return False
    def body():
        parent = api.parent()
        diag = None
        diag_n = int(g.get('diag_n', 0))
        if diag_n > 0:
            try:
                diag = api.diagnose(parent, 'diag', diag_n)
            except Exception:
                diag = None
        n_prop = int(g.get('n_prop', 8))
        n_t = 0
        if diag and isinstance(diag, dict) and 'id' in diag:
            n_t = int(round(n_prop * float(g.get('frac_targeted', 0.0))))
        props = []
        if n_t:
            try:
                props = list(api.targeted(diag['id'])[:n_t])
            except Exception:
                props = []
        sigma = float(g.get('sigma', 0.1))
        p_gene = float(g.get('p_gene', 0.35))
        div = float(g.get('diversity', 0.0))
        tries = 0
        while len(props) < n_prop and tries < 20 * max(1, n_prop):
            tries += 1
            try:
                c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
            except Exception:
                break
            if div and close_to_any(c, props, div):
                continue
            props.append(c)
        pres = bool(g.get('preserve_parent', True))
        cands = props + ([parent] if pres else [])
        if not cands:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATES', 'n_candidates': 0}
        pidx = len(cands) - 1 if pres else None
        alive = list(range(len(cands)))
        scores = {i: [] for i in alive}
        stages = (int(g.get('s1', 8)), int(g.get('s2', 4)), int(g.get('s3', 2)))
        keep = (float(g.get('keep1', 0.5)), float(g.get('keep2', 0.5)), 0.0)
        ea = float(g.get('early_abort', 0.0))
        for k, n in enumerate(stages):
            if left() < n * len(alive) + 20:
                return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_LOW', 'n_candidates': len(props)}
            for i in alive:
                r = safe_score(cands[i], 'main', len(scores[i]), len(scores[i]) + n)
                if r is None:
                    return {'submitted': False, 'successor': None, 'outcome': 'SCORE_FAILED', 'n_candidates': len(props)}
                scores[i] += r
            means = {i: sum(scores[i]) / len(scores[i]) for i in alive if len(scores[i]) > 0}
            if not means:
                return {'submitted': False, 'successor': None, 'outcome': 'NO_SCORES', 'n_candidates': len(props)}
            if k == 0 and ea > 0:
                if pidx is not None and pidx in means:
                    ref = means[pidx]
                else:
                    pr = safe_score(parent, 'main', 0, n)
                    if not pr:
                        return {'submitted': False, 'successor': None, 'outcome': 'SCORE_FAILED', 'n_candidates': len(props)}
                    ref = sum(pr) / len(pr)
                others = [v for i, v in means.items() if i != pidx]
                if others and max(others) < ref + ea:
                    return {'submitted': False, 'successor': None, 'outcome': 'EARLY_ABORT', 'n_candidates': len(props)}
            nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
            alive = sorted(alive, key=lambda i: (-means.get(i, float('-inf')), i))[:nk]
        best = alive[0]
        if pidx is not None and best == pidx:
            return {'submitted': False, 'successor': None, 'outcome': 'PARENT_WON_SCREEN', 'n_candidates': len(props)}
        conf_n = int(g.get('conf_n', 16))
        margin = float(g.get('accept_margin', 0.0))
        if left() < 2 * conf_n:
            return {'submitted': False, 'successor': None, 'outcome': 'BUDGET_LOW', 'n_candidates': len(props)}
        pc = safe_score(parent, 'conf', 0, conf_n)
        bc = safe_score(cands[best], 'conf', 0, conf_n)
        if not pc or not bc:
            return {'submitted': False, 'successor': None, 'outcome': 'CONFIRM_FAILED', 'n_candidates': len(props)}
        m = min(len(pc), len(bc))
        d = [b - p for b, p in zip(bc[:m], pc[:m])]
        gain = sum(d) / len(d) if d else 0.0
        h = len(d) // 2
        halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
        sub = gain > margin and halves_ok
        return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': len(props)}
    try:
        return body()
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'PROCEDURE_ERROR', 'n_candidates': 0}
