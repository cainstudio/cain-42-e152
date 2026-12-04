import math
def lcb_score(xs, k):
    if not xs:
        return -1e9
    m = sum(xs) / len(xs)
    if len(xs) < 2:
        return m
    var = sum((x - m) ** 2 for x in xs) / (len(xs) - 1)
    return m - k * math.sqrt(var / len(xs))
def research(g, api):
    parent = api.parent()
    diag = None
    diag_n = g.get("diag_n", 0)
    if diag_n > 0:
        diag = api.diagnose(parent, "diag", diag_n)
    diag_id = diag.get("id") if isinstance(diag, dict) else None
    n_prop = g.get("n_prop", 8)
    n_t = int(round(n_prop * g.get("frac_targeted", 0.0))) if diag_id is not None else 0
    props = list(api.targeted(diag_id)[:n_t]) if n_t else []
    tries = 0
    while len(props) < n_prop and tries < 20 * n_prop:
        tries += 1
        c = api.jitter(parent, g.get("sigma", 0.1), genes=True, p_gene=g.get("p_gene", 0.35))
        if g.get("diversity", 0) and any(api.dist(c, q) < g["diversity"] for q in props):
            continue
        props.append(c)
    preserve = g.get("preserve_parent", True)
    cands = props + ([parent] if preserve else [])
    pidx = len(cands) - 1 if preserve else None
    alive = list(range(len(cands)))
    scores = {i: [] for i in alive}
    stages = (g.get("s1", 4), g.get("s2", 8), g.get("s3", 16))
    keep = (g.get("keep1", 0.5), g.get("keep2", 0.5), 0.0)
    parent_s1 = None
    lcb_k = g.get("lcb_k", 0.5)
    for k, n in enumerate(stages):
        for i in alive:
            scores[i] += api.score(cands[i], "main", len(scores[i]), n)
        means = {i: sum(scores[i]) / len(scores[i]) for i in alive}
        rank = {i: lcb_score(scores[i], lcb_k) for i in alive}
        if k == 0 and g.get("early_abort", 0) > 0:
            if parent_s1 is None:
                parent_s1 = sum(api.score(parent, "main", 0, n)) / n
            ref = means[pidx] if pidx is not None else parent_s1
            others = [v for i, v in means.items() if i != pidx]
            if others and max(others) < ref + g["early_abort"]:
                return {"submitted": False, "successor": None, "outcome": "EARLY_ABORT", "n_candidates": len(props)}
        nk = 1 if k == 2 else max(1, int(round(len(alive) * keep[k])))
        alive = sorted(alive, key=lambda i: (-rank[i], i))[:nk]
    best = alive[0]
    if pidx is not None and best == pidx:
        return {"submitted": False, "successor": None, "outcome": "PARENT_WON_SCREEN", "n_candidates": len(props)}
    nc = g.get("conf_n", 16)
    pc = api.score(parent, "conf", 0, nc)
    bc = api.score(cands[best], "conf", 0, nc)
    diffs = [b - p for b, p in zip(bc, pc)]
    gain = sum(diffs) / nc
    se = math.sqrt(sum((d - gain) ** 2 for d in diffs) / max(1, nc - 1) / nc) if nc > 1 else 0.0
    sub = gain > g.get("accept_margin", 0.0) and gain > se
    return {"submitted": sub, "successor": cands[best] if sub else None, "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}