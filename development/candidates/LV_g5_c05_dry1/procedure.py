def research(g, api):
    parent = api.parent()
    def left():
        return api.budget()["left"]
    diag = None
    if g["diag_n"] > 0 and left() >= g["diag_n"]:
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
    cands = props + ([parent] if g["preserve_parent"] else [])
    if not cands:
        return {"submitted": False, "successor": None, "outcome": "NO_CANDIDATES", "n_candidates": 0}
    pidx = len(cands) - 1 if g["preserve_parent"] else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    stages = (max(0, int(g["s1"])), max(0, int(g["s2"])), max(0, int(g["s3"])))
    keep = (g["keep1"], g["keep2"], 0.0)
    parent_s1 = None
    for k, n in enumerate(stages):
        n = min(n, left() // max(1, len(alive)))
        if n <= 0:
            break
        for i in alive:
            scores[i] += list(api.score(cands[i], "main", len(scores[i]), len(scores[i]) + n))
        means = {i: (sum(scores[i]) / len(scores[i])) if scores[i] else float("-inf") for i in alive}
        if k == 0 and g["early_abort"] > 0:
            if pidx is not None:
                ref = means[pidx]
            else:
                pv = api.score(parent, "main", 0, n)
                parent_s1 = sum(pv) / len(pv) if pv else float("-inf")
                ref = parent_s1
            others = [v for i, v in means.items() if i != pidx]
            if not others or max(others) < ref + g["early_abort"]:
                return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-means[i], i))[:nk]
    if not alive:
        return {"submitted": False, "successor": None, "outcome": "NO_SURVIVOR", "n_candidates": len(props)}
    best = alive[0]
    if pidx is not None and best == pidx:
        return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": len(props)}
    cn = min(int(g["conf_n"]), left() // 2)
    if cn <= 0:
        return {"submitted": False, "successor": None, "outcome": "NO_BUDGET_CONFIRM", "n_candidates": len(props)}
    pc = list(api.score(parent, "conf", 0, cn))
    bc = list(api.score(cands[best], "conf", 0, cn))
    denom = max(1, min(len(pc), len(bc)))
    gain = (sum(bc[:denom]) - sum(pc[:denom])) / denom
    sub = gain > g["accept_margin"]
    return {"submitted": sub, "successor": cands[best] if sub else None, "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
