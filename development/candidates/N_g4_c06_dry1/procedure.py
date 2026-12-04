def research(g, api):
    def gk(name, default):
        return g.get(name, default)
    def safe_int(x, d):
        try:
            return int(round(float(x)))
        except Exception:
            return d
    def spend_ok(cost):
        try:
            return api.budget()["left"] >= cost
        except Exception:
            return False
    try:
        parent = api.parent()
        n_prop = max(1, safe_int(gk("n_prop", 8), 8))
        diag_n = safe_int(gk("diag_n", 0), 0)
        frac = float(gk("frac_targeted", 0.0))
        sigma = float(gk("sigma", 0.1))
        p_gene = float(gk("p_gene", 0.35))
        diversity = float(gk("diversity", 0.0))
        preserve = bool(gk("preserve_parent", True))
        s1 = max(1, safe_int(gk("s1", 10), 10))
        s2 = max(s1, safe_int(gk("s2", 30), 30))
        s3 = max(s2, safe_int(gk("s3", 60), 60))
        keep1 = float(gk("keep1", 0.5))
        keep2 = float(gk("keep2", 0.5))
        conf_n = max(1, safe_int(gk("conf_n", 20), 20))
        early_abort = float(gk("early_abort", 0.0))
        accept_margin = float(gk("accept_margin", 0.0))

        diag = None
        if diag_n > 0 and spend_ok(diag_n):
            diag = api.diagnose(parent, "diag", diag_n)
        n_t = int(round(n_prop * frac)) if diag else 0
        props = []
        if n_t > 0:
            try:
                props = list(api.targeted(diag["id"]))[:n_t]
            except Exception:
                props = []
        tries = 0
        while len(props) < n_prop and tries < 20 * n_prop:
            tries += 1
            c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
            if diversity > 0 and any(api.dist(c, q) < diversity for q in props):
                continue
            props.append(c)
        cands = props + ([parent] if preserve else [])
        if not cands:
            return {"submitted": False, "successor": None, "outcome": "NO_SUBMISSION", "n_candidates": 0}
        pidx = len(cands) - 1 if preserve else None
        scores = {i: [] for i in range(len(cands))}
        alive = list(range(len(cands)))
        stages = (s1, s2, s3)
        keeps = (keep1, keep2)
        parent_s1 = None
        for k, n in enumerate(stages):
            cost = sum(n - len(scores[i]) for i in alive)
            if not spend_ok(cost):
                return {"submitted": False, "successor": None, "outcome": "BUDGET_STOP", "n_candidates": len(props)}
            for i in alive:
                need = n - len(scores[i])
                if need > 0:
                    scores[i] += list(api.score(cands[i], "main", len(scores[i]), n))
            means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float("-inf") for i in alive}
            if k == 0 and early_abort > 0:
                if pidx is None:
                    if spend_ok(n):
                        parent_s1 = sum(api.score(parent, "main", 0, n)) / n
                    ref = parent_s1
                else:
                    ref = means[pidx]
                others = [v for i, v in means.items() if i != pidx]
                if ref is not None and others and max(others) < ref + early_abort:
                    return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": len(props)}
            if k < 2:
                nk = max(1, int(round(len(alive) * keeps[k])))
            else:
                nk = 1
            alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        best = alive[0]
        if pidx is not None and best == pidx:
            return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": len(props)}
        if not spend_ok(2 * conf_n):
            return {"submitted": False, "successor": None, "outcome": "BUDGET_STOP", "n_candidates": len(props)}
        pc = list(api.score(parent, "conf", 0, conf_n))
        bc = list(api.score(cands[best], "conf", 0, conf_n))
        gain = (sum(bc) - sum(pc)) / float(conf_n)
        sub = gain > accept_margin
        return {"submitted": sub, "successor": cands[best] if sub else None, "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
    except Exception:
        return {"submitted": False, "successor": None, "outcome": "NO_SUBMISSION", "n_candidates": 0}
