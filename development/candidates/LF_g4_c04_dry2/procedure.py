import math, random
def research(g, api):
    sigma = g.get('sigma', 0.2) if isinstance(g, dict) else 0.2
    diversity = g.get('diversity', 0.05) if isinstance(g, dict) else 0.05
    rng = random.Random(1)
    parent = api.parent()
    lo = max(sigma / 4.0, 1e-3)
    hi = sigma * 2.0
    def sample_sigma():
        return math.exp(rng.uniform(math.log(lo), math.log(hi)))
    def mean(xs):
        return sum(xs) / len(xs) if xs else 0.0
    try:
        cands = []
        tries = 0
        while len(cands) < 8 and tries < 64:
            tries += 1
            c = api.jitter(parent, sample_sigma(), genes=True, p_gene=0.35)
            if api.dist(c, parent) < diversity:
                continue
            if any(api.dist(c, d) < diversity for d in cands):
                continue
            cands.append(c)
        if not cands:
            return {'submitted': False, 'successor': None, 'outcome': 'no_candidates', 'n_candidates': 0}
        n_cands = len(cands)
        alive = [[c, []] for c in cands]
        start = 0
        width = 8
        for stage in range(3):
            end = start + width
            base = api.score(parent, 'main', start, end)
            for entry in alive:
                s = api.score(entry[0], 'main', start, end)
                entry[1] += [a - b for a, b in zip(s, base)]
            alive.sort(key=lambda e: -mean(e[1]))
            alive = alive[:max(1, len(alive) // 2)]
            start = end
            width *= 2
            if len(alive) == 1:
                break
        best = alive[0][0]
        conf_base = api.score(parent, 'conf', 0, 16)
        conf = api.score(best, 'conf', 0, 16)
        gain = mean([a - b for a, b in zip(conf, conf_base)])
        if gain > 0:
            return {'submitted': True, 'successor': best, 'outcome': 'promoted', 'n_candidates': n_cands}
        return {'submitted': False, 'successor': None, 'outcome': 'not_confirmed', 'n_candidates': n_cands}
    except Exception as e:
        return {'submitted': False, 'successor': None, 'outcome': 'budget_or_error', 'n_candidates': 0}
