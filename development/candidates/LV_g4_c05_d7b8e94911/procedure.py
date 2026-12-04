def research(g, api):
    parent = api.parent()
    cands = [parent] + [api.jitter(parent, 0.2) for _ in range(8)]
    means = [0.0] * len(cands)
    pidx = 0
    n = 10
    alive = list(range(len(cands)))
    try:
        while len(alive) > 1 and api.budget()["left"] >= n * len(alive):
            for i in alive:
                s = api.score(cands[i], "main", 0, n)
                means[i] = sum(s) / len(s)
            order = sorted(alive, key=lambda i: (-means[i], 0 if i == pidx else 1, i))
            alive = order[:max(1, len(order) // 2)]
            n *= 2
        best = alive[0]
        if best == pidx:
            return {"submitted": False, "successor": None, "outcome": "parent_kept", "n_candidates": len(cands)}
        if api.budget()["left"] < 60:
            return {"submitted": False, "successor": None, "outcome": "no_budget_confirm", "n_candidates": len(cands)}
        cb = api.score(cands[best], "conf", 0, 30)
        cp = api.score(parent, "conf", 0, 30)
        if sum(cb) / len(cb) > sum(cp) / len(cp):
            return {"submitted": True, "successor": cands[best], "outcome": "promoted", "n_candidates": len(cands)}
        return {"submitted": False, "successor": None, "outcome": "confirm_failed", "n_candidates": len(cands)}
    except Exception:
        return {"submitted": False, "successor": None, "outcome": "budget_exceeded", "n_candidates": len(cands)}
