import math
import statistics

def research(g, api):
    parent = api.parent()
    ...  # unchanged screening and targeted-proposal pipeline as in parent
    pc = api.score(parent, "conf", 0, g["conf_n"])
    bc = api.score(cands[best], "conf", 0, g["conf_n"])
    d = [b - p for b, p in zip(bc, pc)]
    n = len(d)
    gain = sum(d) / n
    se = (statistics.stdev(d) / math.sqrt(n)) if n > 1 else 0.0
    sub = gain - g.get("z_conf", 1.0) * se > g["accept_margin"]
    return {"submitted": sub, "successor": cands[best] if sub else None, "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
