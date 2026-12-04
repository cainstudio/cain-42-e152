def research(g, api):
    parent = api.parent()
    diag = None
    if g["diag_n"] > 0:
        diag = api.diagnose(parent, "diag", g["diag_n"])
    n_t = int(round(g["n_prop"] * g["frac_targeted"])) if diag else 0
    props = list(api.targeted(diag["id"]))[:n_t] if n_t else []
    tries = 0
    while len(props) < g["n_prop"] and tries < 20 * max(1, g["n_prop"]):
        tries += 1
        c = api.jitter(parent, g["sigma"], genes=True, p_gene=g["p_gene"])
        if g["diversity"] and any(api.dist(c, q) < g["diversity"] for q in props):
            continue
        props.append(c)
    has_parent = bool(g["preserve_parent"]) or len(props) == 0
    cands = props + ([parent] if has_parent else [])
    if not cands:
        return {"submitted": False, "successor": None, "outcome": "NO_CANDIDATES", "n_candidates": 0}
    pidx = len(cands) - 1 if has_parent else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (int(g["s1"]), int(g["s2"]), int(g["s3"]))
    keep = (g["keep1"], g["keep2"])
    parent_scores = []
    for k, n in enumerate(stages):
        n = max(1, n)
        for i in alive:
            start = len(scores[i])
            if start < n:
                scores[i] += list(api.score(cands[i], "main", start, n))
        means = {i: (sum(scores[i]) / max(1, len(scores[i]))) for i in alive}
        if k == 0 and g["early_abort"] > 0:
            if pidx is None:
                parent_scores = list(api.score(parent, "main", 0, n))
                ref = sum(parent_scores) / max(1, len(parent_scores))
            else:
                ref = means[pidx]
            others = [v for i, v in means.items() if i != pidx]
            best_other = max(others) if others else float("-inf")
            if best_other < ref + g["early_abort"]:
                return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": len(props)}
        if k == 2:
            nk = 1
        else:
            nk = max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], 0 if i == pidx else 1, i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": len(props)}
    conf_n = max(1, int(g["conf_n"]))
    pc = list(api.score(parent, "conf", 0, conf_n))
    bc = list(api.score(cands[best], "conf", 0, conf_n))
    gain = (sum(bc) - sum(pc)) / max(1, min(len(pc), len(bc)))
    sub = gain > g["accept_margin"]
    return {"submitted": sub, "successor": cands[best] if sub else None,
            "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
