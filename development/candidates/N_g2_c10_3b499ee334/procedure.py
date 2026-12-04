def research(g, api):
    import math, random
    from statistics import mean, stdev
    parent = api.parent()
    rng = random.Random(0)
    cands = []
    try:
        d = api.diagnose(parent, "diag", 20)
        cands = list(api.targeted(d["id"], parent))
    except Exception:
        cands = []
    for _ in range(8):
        cands.append(api.jitter(parent, 0.1, True, 0.35))
    try:
        base = list(api.score(parent, "main", 0, 30))
    except Exception:
        return {"submitted": False, "successor": None, "outcome": "budget_exhausted", "n_candidates": len(cands)}
    scored = []
    for c in cands:
        if api.budget()["left"] < 80:
            break
        try:
            u = list(api.score(c, "main", 0, 30))
        except Exception:
            break
        diff = [a - b for a, b in zip(u, base)]
        scored.append((mean(diff), c))
    if not scored:
        return {"submitted": False, "successor": None, "outcome": "no_candidate", "n_candidates": len(cands)}
    scored.sort(key=lambda t: -t[0])
    top_c = scored[0][1]
    if scored[0][0] <= 0:
        return {"submitted": False, "successor": None, "outcome": "no_improvement", "n_candidates": len(cands)}
    try:
        pc = list(api.score(parent, "conf", 0, 40))
        cc = list(api.score(top_c, "conf", 0, 40))
    except Exception:
        return {"submitted": False, "successor": None, "outcome": "budget_exhausted", "n_candidates": len(cands)}
    diffs = [a - b for a, b in zip(cc, pc)]
    n = len(diffs)
    s = stdev(diffs) if n > 1 else 0.0
    lb = mean(diffs) - 1.645 * s / math.sqrt(n) if n > 0 else -1.0
    if lb > 0:
        return {"submitted": True, "successor": top_c, "outcome": "promoted", "n_candidates": len(cands)}
    return {"submitted": False, "successor": None, "outcome": "not_confirmed", "n_candidates": len(cands)}
