import math
def research(g, api):
    parent = api.parent()
    diag = None
    diag_n = int(g.get("diag_n", 0) or 0)
    if diag_n > 0:
        diag = api.diagnose(parent, "diag", diag_n)
    n_prop = max(0, int(g.get("n_prop", 0) or 0))
    frac = float(g.get("frac_targeted", 0.0) or 0.0)
    n_t = int(round(n_prop * frac)) if (diag and n_prop > 0) else 0
    props = []
    if n_t > 0 and diag is not None and "id" in diag:
        try:
            props = list(api.targeted(diag["id"]) or [])[:n_t]
        except Exception:
            props = []
    sigma = float(g.get("sigma", 0.1) or 0.1)
    p_gene = float(g.get("p_gene", 0.35) or 0.35)
    div = float(g.get("diversity", 0.0) or 0.0)
    tries = 0
    while len(props) < n_prop and tries < 20 * max(1, n_prop):
        tries += 1
        c = api.jitter(parent, sigma, genes=True, p_gene=p_gene)
        if div and any(api.dist(c, q) < div for q in props):
            continue
        props.append(c)
    preserve = bool(g.get("preserve_parent", True))
    cands = props + ([parent] if preserve else [])
    if not cands:
        return {"submitted": False, "successor": None, "outcome": "NO_CANDIDATES", "n_candidates": 0}
    alive = list(range(len(cands)))
    scores = {i: [] for i in range(len(cands))}
    s1 = max(1, int(g.get("s1", 8)))
    s2 = max(s1 + 1, int(g.get("s2", 16)))
    s3 = max(s2 + 1, int(g.get("s3", 32)))
    stages = (s1, s2, s3)
    keep = (float(g.get("keep1", 0.5)), float(g.get("keep2", 0.5)), 0.0)
    pidx = len(cands) - 1 if preserve else None
    parent_s1 = None
    early = float(g.get("early_abort", 0.0) or 0.0)
    for k, n in enumerate(stages):
        for i in alive:
            need = n - len(scores[i])
            if need > 0:
                scores[i] += list(api.score(cands[i], "main", len(scores[i]), n) or [])
        means = {}
        lcb = {}
        for i in alive:
            s = scores[i]
            if not s:
                means[i] = -float("inf")
                lcb[i] = -float("inf")
                continue
            m = sum(s) / len(s)
            var = sum((x - m) ** 2 for x in s) / max(1, len(s) - 1)
            sem = math.sqrt(var / len(s))
            means[i] = m
            lcb[i] = m - sem
        if k == 0 and early > 0:
            if pidx is not None:
                ref = means.get(pidx, -float("inf"))
            else:
                if parent_s1 is None:
                    ps = list(api.score(parent, "main", 0, n) or [])
                    parent_s1 = sum(ps) / len(ps) if ps else -float("inf")
                ref = parent_s1
            rivals = [v for i, v in means.items() if i != pidx]
            if not rivals or max(rivals) < ref + early:
                return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": len(props)}
        if k == 2:
            nk = 1
        else:
            nk = max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-lcb[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": len(props)}
    conf_n = max(1, int(g.get("conf_n", 32)))
    pc = list(api.score(parent, "conf", 0, conf_n) or [])
    bc = list(api.score(cands[best], "conf", 0, conf_n) or [])
    if not pc or not bc:
        return {"submitted": False, "successor": None, "outcome": "CONFIRMATION_REJECTED", "n_candidates": len(props)}
    gain = (sum(bc) / len(bc)) - (sum(pc) / len(pc))
    sub = gain > float(g.get("accept_margin", 0.0) or 0.0)
    return {"submitted": sub, "successor": cands[best] if sub else None,
            "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
