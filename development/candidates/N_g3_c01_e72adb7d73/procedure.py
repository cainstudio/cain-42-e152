import math
def _stats(xs):
    n=len(xs)
    if n==0:
        return (-1e9,0.0)
    m=sum(xs)/n
    if n<2:
        return (m,0.0)
    v=sum((x-m)**2 for x in xs)/(n-1)
    return (m,math.sqrt(v/n))
def _rank(xs):
    m,se=_stats(xs)
    return m-0.5*se
def research(g, api):
    parent=api.parent()
    left=api.budget()['left']
    d=api.diagnose(parent,'main',min(30,max(5,left//20)))
    pool=[parent]+list(api.targeted(d['id'],parent))
    pool+=[api.jitter(parent,0.1) for _ in range(8)]
    xs=[[] for _ in pool]
    alive=list(range(len(pool)))
    off=0
    step=8
    while len(alive)>1:
        if api.budget()['left']<len(alive)*step:
            break
        for i in alive:
            xs[i]+=api.score(pool[i],'diag',off,off+step)
        off+=step
        alive.sort(key=lambda i:-_rank(xs[i]))
        alive=alive[:max(1,len(alive)//2)]
    best=alive[0]
    if api.budget()['left']>=32:
        cb=api.score(pool[best],'conf',0,16)
        cp=api.score(parent,'conf',0,16)
        if _stats(cb)[0]>_stats(cp)[0]:
            return {'submitted':True,'successor':pool[best],'outcome':'confirmed','n_candidates':len(pool)}
    return {'submitted':False,'successor':None,'outcome':'no_confirmed_improvement','n_candidates':len(pool)}