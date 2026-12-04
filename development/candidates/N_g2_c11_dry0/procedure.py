def research(g, api):
    ...
    pc = api.score(parent, "conf", 0, g["conf_n"])
    bc = api.score(cands[best], "conf", 0, g["conf_n"])
    diffs = [b - p for b, p in zip(bc, pc)]
    gain = sum(diffs) / len(diffs)
    se = statistics.pstdev(diffs) / math.sqrt(len(diffs))
    sub = gain > g["accept_margin"] + g.get("z", 1.0) * se
    return {"submitted": sub, "successor": cands[best] if sub else None, "outcome": "SUBMITTED" if sub else "CONFIRMATION_REJECTED", "n_candidates": len(props)}
# requires: import math, statistics (both allowed)