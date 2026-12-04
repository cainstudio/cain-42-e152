import math
import random

def research(g, api):
    parent = api.parent()
    if not isinstance(parent, dict):
        parent = g if isinstance(g, dict) else {}
    sigma = float(parent.get("sigma", 0.2)) if isinstance(parent, dict) else 0.2
    n_base = 20
    n_try = 10
    cap = 8
    cands = []
    best = parent
    try:
        base = api.score(parent, "main", 0, n_base)
        best_u = sum(base) / max(1, len(base))
        seen = [parent]
        for i in range(cap):
            s = sigma if i % 2 == 0 else sigma / 2.0
            c = api.jitter(parent, s)
            if any(api.dist(c, o) < 1e-9 for o in seen):
                continue
            if api.dist(c, parent) < 1e-9:
                continue
            seen.append(c)
            u = api.score(c, "main", 0, n_try)
            mu = sum(u) / max(1, len(u))
            cands.append((mu, c))
        if cands:
            mu, c = max(cands, key=lambda t: t[0])
            if mu > best_u + 0.02:
                conf = api.score(c, "conf", 0, n_try)
                cu = sum(conf) / max(1, len(conf))
                pu = api.score(parent, "conf", 0, n_try)
                pu = sum(pu) / max(1, len(pu))
                if cu > pu:
                    best = c
                    return {"submitted": True, "successor": best, "outcome": "promoted", "n_candidates": len(cands)}
        return {"submitted": False, "successor": None, "outcome": "no_improvement", "n_candidates": len(cands)}
    except Exception as e:
        return {"submitted": False, "successor": None, "outcome": "budget_or_error", "n_candidates": len(cands)}
