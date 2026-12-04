def research(g, api):
    parent = api.parent()
    diag = None
    if g["diag_n"] > 0:
        diag = api.diagnose(parent, "diag", g["diag_n"])
    n_t = int(round(g["n_prop"] * g["frac_targeted"])) if diag else 0
    props = list(api.targeted(diag["id"]))[:n_t] if n_t else []
    props = props[:g["n_prop"]]
    tries = 0
    radius = g["diversity"]
    while len(props) < g["n_prop"] and tries < 20 * max(1, g["n_prop"]):
        tries += 1
        c = api.jitter(parent, g["sigma"], genes=True, p_gene=g["p_gene"])
        if radius and (api.dist(c, parent) < radius or any(api.dist(c, q) < radius for q in props)):
            if tries % (2 * max(1, g["n_prop"])) == 0:
                radius = radius * 0.5
            continue
        props.append(c)
    has_parent = bool(g["preserve_parent"]) or not props
    cands = props + ([parent] if has_parent else [])
    if not cands:
        cands = [parent]
        has_parent = True
    pidx = len(cands) - 1 if has_parent else None
    n_props = len(props)
    try:
        alive = list(range(len(cands)))
        scores = {i: [] for i in alive}
        stages = (max(1, g["s1"]), max(1, g["s2"]), max(1, g["s3"]))
        keep = (g["keep1"], g["keep2"], 0.0)
        means = {}
        for k, n in enumerate(stages):
            for i in alive:
                scores[i] += list(api.score(cands[i], "main", len(scores[i]), n))
            means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float("-inf") for i in alive}
            if k == 0 and g["early_abort"] > 0 and pidx is not None:
                others = [v for i, v in means.items() if i != pidx]
                if not others:
                    return {"submitted": False, "successor": None, "outcome": "PARENT_ONLY", "n_candidates": n_props}
                if max(others) < means[pidx] + g["early_abort"]:
                    return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": n_props}
            nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
            alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
        best = alive[0]
        if pidx is not None and best == pidx:
            return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": n_props}
        conf_n = max(1, g["conf_n"])
        pc = list(api.score(parent, "conf", 0, conf_n))
        bc = list(api.score(cands[best], "conf", 0, conf_n))
        gain = (sum(bc) - sum(pc)) / conf_n
        sub = gain > g["accept_margin"]
        return {"submitted": sub, "successor": cands[best] if sub else None,
                "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": n_props}
    except Exception:
        return {"submitted": False, "successor": None, "outcome": "BUDGET_OR_ERROR", "n_candidates": n_props}
