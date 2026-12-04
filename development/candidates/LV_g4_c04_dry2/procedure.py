import math
import statistics

def research(g, api):
    p = {"z_conf": 1.0, "accept_margin": 0.0, "conf_n": 40, "n_cand": 8, "screen_n": 20, "sigma": 0.1}
    if g:
        for k in p:
            if k in g:
                p[k] = g[k]
    parent = api.parent()
    cands = [parent] + [api.jitter(parent, p["sigma"]) for _ in range(p["n_cand"])]
    need = p["n_cand"] * p["screen_n"] + 2 * p["conf_n"]
    if api.budget()["left"] < need:
        return {"submitted": False, "successor": None, "outcome": "insufficient_budget", "n_candidates": len(cands)}
    means = []
    for c in cands[1:]:
        s = api.score(c, "main", 0, p["screen_n"])
        means.append(statistics.mean(s))
    best_i = max(range(len(means)), key=lambda i: means[i])
    best = cands[best_i + 1]
    pc = api.score(parent, "conf", 0, p["conf_n"])
    bc = api.score(best, "conf", 0, p["conf_n"])
    d = [b - q for b, q in zip(bc, pc)]
    m = statistics.mean(d)
    s = statistics.stdev(d) if len(d) > 1 else 0.0
    lcb = m - p["z_conf"] * s / math.sqrt(len(d))
    sub = lcb > p["accept_margin"]
    return {"submitted": bool(sub), "successor": best if sub else None, "outcome": "promoted" if sub else "rejected_lcb", "n_candidates": len(cands), "gain": m, "lcb": lcb}
