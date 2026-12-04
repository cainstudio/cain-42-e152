import math
def _mean(xs):
    return sum(xs) / len(xs) if xs else -1e9
def research(g, api):
    parent = api.parent()
    cands = []
    try:
        d = api.diagnose(parent, 'main', 20)
        cands.extend(api.targeted(d['id'], parent))
    except Exception:
        pass
    for _ in range(12):
        cands.append(api.jitter(parent, 0.1))
    try:
        base_main = _mean(api.score(parent, 'main', 0, 15))
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_exhausted', 'n_candidates': len(cands)}
    scored = []
    for c in cands[:40]:
        try:
            scored.append((_mean(api.score(c, 'main', 0, 15)), c))
        except Exception:
            break
    if not scored:
        return {'submitted': False, 'successor': None, 'outcome': 'no_candidates', 'n_candidates': len(cands)}
    scored.sort(key=lambda t: -t[0])
    best = scored[0][1]
    if scored[0][0] <= base_main:
        return {'submitted': False, 'successor': None, 'outcome': 'no_improvement', 'n_candidates': len(scored)}
    conf_n = 30
    try:
        pc = _mean(api.score(parent, 'conf', 0, conf_n))
        bc = _mean(api.score(best, 'conf', 0, conf_n))
        pd = _mean(api.score(parent, 'diag', 0, 20))
        bd = _mean(api.score(best, 'diag', 0, 20))
    except Exception:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_exhausted', 'n_candidates': len(scored)}
    ok = bc > pc and bd >= pd
    return {'submitted': ok, 'successor': best if ok else None, 'outcome': 'transfer_pass' if ok else 'transfer_fail', 'n_candidates': len(scored)}
