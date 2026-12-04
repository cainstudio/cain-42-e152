import math
def _mean_se(d):
    m = sum(d) / len(d)
    v = sum((x - m) ** 2 for x in d) / max(1, len(d) - 1)
    return m, math.sqrt(v / len(d))

def research(g, api):
    parent = api.parent()
    n_s = g.get('screen_n', 16)
    n_c = g.get('conf_n', 24)
    margin = g.get('accept_margin', 0.0)
    fail = {'submitted': False, 'successor': None, 'outcome': 'NO_SUBMISSION', 'n_candidates': 0}
    try:
        diag = api.diagnose(parent, 'diag', g.get('diag_n', 8))
        props = list(api.targeted(diag['id'], parent))
        for _ in range(g.get('n_jit', 6)):
            props.append(api.jitter(parent, g.get('sigma', 0.1)))
        if not props:
            return fail
        reserve = 2 * n_c
        if api.budget()['left'] < n_s + reserve:
            return fail
        pbase = api.score(parent, 'main', 0, n_s)
        best, best_gain = None, None
        scored = 0
        for c in props:
            if api.budget()['left'] < n_s + reserve:
                break
            sc = api.score(c, 'main', 0, n_s)
            scored += 1
            gain = sum(b - p for b, p in zip(sc, pbase)) / n_s
            if best_gain is None or gain > best_gain:
                best, best_gain = c, gain
        if best is None or best_gain <= margin:
            return {'submitted': False, 'successor': None, 'outcome': 'NO_CANDIDATE_BEATS_PARENT', 'n_candidates': scored}
        pc = api.score(parent, 'conf', 0, n_c)
        bc = api.score(best, 'conf', 0, n_c)
        d = [b - p for b, p in zip(bc, pc)]
        m, se = _mean_se(d)
        if m > margin and m - se < margin and api.budget()['left'] >= 2 * n_c:
            pc2 = api.score(parent, 'conf', n_c, 2 * n_c)
            bc2 = api.score(best, 'conf', n_c, 2 * n_c)
            d += [b - p for b, p in zip(bc2, pc2)]
            m, se = _mean_se(d)
        h = len(d) // 2
        halves_ok = h > 0 and sum(d[:h]) > 0 and sum(d[h:]) > 0
        sub = m > margin and halves_ok
        return {'submitted': sub, 'successor': best if sub else None, 'outcome': 'SUBMITTED' if sub else 'CONFIRMATION_REJECTED', 'n_candidates': scored}
    except Exception:
        return fail