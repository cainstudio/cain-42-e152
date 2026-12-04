import statistics, math
def research(g, api):
    cfg = {'conf_n': 40, 'accept_margin': 0.01, 'main_n': 60, 'n_cand': 12, 'sigma': 0.2}
    if g:
        cfg.update(g)
    parent = api.parent()
    need = cfg['n_cand']*cfg['main_n'] + cfg['main_n'] + 2*cfg['conf_n']
    if api.budget()['left'] < need:
        return {'submitted': False, 'successor': None, 'outcome': 'insufficient_budget', 'n_candidates': 0}
    cands = [api.jitter(parent, cfg['sigma']) for _ in range(cfg['n_cand'])]
    pm = api.score(parent, 'main', 0, cfg['main_n'])
    pmean = sum(pm)/len(pm)
    scores = []
    for c in cands:
        s = api.score(c, 'main', 0, cfg['main_n'])
        scores.append(sum(s)/len(s) - pmean)
    best = max(range(len(cands)), key=lambda i: scores[i])
    if scores[best] <= 0:
        return {'submitted': False, 'successor': None, 'outcome': 'no_improvement', 'n_candidates': len(cands)}
    pc = api.score(parent, 'conf', 0, cfg['conf_n'])
    bc = api.score(cands[best], 'conf', 0, cfg['conf_n'])
    d = [b - p for b, p in zip(bc, pc)]
    gain = sum(d) / len(d)
    se = statistics.stdev(d) / math.sqrt(len(d)) if len(d) > 1 else float('inf')
    sub = gain > cfg['accept_margin'] and gain - 1.645 * se > 0
    return {'submitted': sub, 'successor': cands[best] if sub else None, 'outcome': 'confirmed' if sub else 'rejected', 'n_candidates': len(cands)}
