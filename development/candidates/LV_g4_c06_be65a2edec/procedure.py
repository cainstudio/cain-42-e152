import math
import statistics

def research(g, api):
    parent = api.parent()
    z = g.get('z', 1.645)
    accept_margin = g.get('accept_margin', 0.0)
    conf_n = g.get('conf_n', 40)
    best = parent
    best_gain = None
    conf_pool = 'conf'
    diffs_best = None
    try:
        base = api.score(parent, conf_pool, 0, conf_n)
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_or_score_error', 'n_candidates': 0}
    n_candidates = 0
    cands = []
    try:
        cands = api.targeted(api.diagnose(parent, 'main', g.get('diag_n', 20))['id'], parent)
    except Exception:
        cands = []
    for c in cands[: g.get('max_cands', 8)]:
        n_candidates += 1
        try:
            cs = api.score(c, conf_pool, 0, conf_n)
        except Exception:
            break
        diffs = [b - p for b, p in zip(cs, base)]
        if len(diffs) < 2:
            continue
        gain = statistics.mean(diffs)
        sd = statistics.stdev(diffs)
        if best_gain is None or gain > best_gain:
            best, best_gain, diffs_best = c, gain, diffs
    if best_gain is None or diffs_best is None:
        return {'submitted': False, 'successor': None, 'outcome': 'no_candidate', 'n_candidates': n_candidates}
    sd = statistics.stdev(diffs_best)
    sub = best_gain > accept_margin + z * sd / math.sqrt(len(diffs_best))
    return {'submitted': bool(sub), 'successor': best if sub else None, 'outcome': 'accepted' if sub else 'rejected_gate', 'n_candidates': n_candidates}
