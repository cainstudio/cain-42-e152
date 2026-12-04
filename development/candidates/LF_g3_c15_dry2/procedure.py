import math
import random

def _cid(cfg):
    return repr(sorted(cfg.items()))

def _mean(xs):
    return sum(xs) / len(xs) if xs else float('-inf')

def _near(api, cfg, memory, thresh):
    for entry in memory.values():
        try:
            if api.dist(cfg, entry['cfg']) <= thresh:
                return entry
        except Exception:
            continue
    return None

def research(g, api):
    N = 24
    THRESH = 0.05
    ROUNDS_CANDS = 4
    RESERVE = 2 * N
    rng = random.Random(0)
    memory = {}
    parent = api.parent()
    pkey = _cid(parent)
    pscores = list(api.score(parent, 'main', 0, N))
    memory[pkey] = {'cfg': parent, 'main': pscores}
    best = {'cfg': parent, 'key': pkey, 'main': pscores, 'mean': _mean(pscores)}
    n_candidates = 0
    outcome = 'no_improvement'
    submitted = False
    successor = None
    try:
        while api.budget()['left'] >= N + RESERVE:
            round_best = None
            for _ in range(ROUNDS_CANDS):
                if api.budget()['left'] < N + RESERVE:
                    break
                c = api.jitter(best['cfg'], 0.1, genes=True, p_gene=0.35)
                n_candidates += 1
                key = _cid(c)
                if key in memory:
                    entry = memory[key]
                else:
                    near = _near(api, c, memory, THRESH)
                    if near is not None:
                        entry = {'cfg': c, 'main': near['main']}
                    else:
                        entry = {'cfg': c, 'main': list(api.score(c, 'main', 0, N))}
                    memory[key] = entry
                m = _mean(entry['main'])
                if m > best['mean'] + 1e-9 and (round_best is None or m > round_best['mean']):
                    round_best = {'cfg': c, 'key': key, 'main': entry['main'], 'mean': m}
            if round_best is not None:
                best = round_best
        if best['key'] != pkey and api.budget()['left'] >= 2 * N:
            cs = list(api.score(best['cfg'], 'conf', 0, N))
            ps = list(api.score(parent, 'conf', 0, N))
            diffs = [a - b for a, b in zip(cs, ps)]
            if diffs:
                mean_d = sum(diffs) / len(diffs)
                frac_pos = sum(1 for d in diffs if d > 0) / len(diffs)
                if mean_d > 0 and frac_pos >= 0.5:
                    submitted = True
                    successor = best['cfg']
                    outcome = 'promoted'
                else:
                    outcome = 'failed_confirmation'
    except Exception as e:
        outcome = 'budget_exceeded'
    return {'submitted': submitted, 'successor': successor, 'outcome': outcome, 'n_candidates': n_candidates}
