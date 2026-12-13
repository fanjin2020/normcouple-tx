"""Revisit original unresolved calls with archived leave-one-out operators and more subdivisions."""
from base import *
from types import SimpleNamespace
sys.path.insert(0,str(SRC/'03_analyze/paths'))
from intervals import JointDesign,NeedSplit,step
def run():
    d=Data()
    X=d.design(0);Z=d.design(1)-X
    model=SimpleNamespace(D=X,E=Z,nc=4,Y=d.Y,yn=np.linalg.norm(d.Y,axis=0))
    J=JointDesign(model)
    ss=read(LINUX/'paths/linear/gene_classes.csv.gz')
    target=np.array([i for i,g in enumerate(ss) if g['class']=='unresolved'])
    assert set(d.genes[target])=={'10274','5121'}
    counts=Counter();tested=0;leaves=[];trace=[]
    def visit(l,r,depth,ix,p,q):
        nonlocal tested
        h=(r-l)/2;m=(l+r)/2
        try:
            op=J.operator(m,h);L,H=J.bounds(op,ix,h)
            p=p.copy();q=q.copy()
            p[ix]=np.maximum(p[ix],L);q[ix]=np.minimum(q[ix],H)
            tested+=1
            assert np.all(p<=q)
        except NeedSplit:pass
        yes=step(p,d.crit+1e-10);maybe=step(q,d.crit-1e-10)
        assert np.all(yes<=maybe) and not np.any(yes[target])
        uncertain=maybe[target]
        if uncertain.any() and depth==10:
            counts.update(d.genes[target[uncertain]].tolist())
            trace.append(dict(left=l,right=r,unresolved=';'.join(d.genes[target[uncertain]])))
        if uncertain.any() and depth<24:
            remain=np.flatnonzero(maybe&~yes)
            visit(l,m,depth+1,remain,p,q);visit(m,r,depth+1,remain,p,q)
        else:
            leaves.append(dict(left=l,right=r,depth=depth,n_upper=int(maybe.sum()),
                unresolved=';'.join(d.genes[target[uncertain]])))
    for i in range(16):
        visit(i/16,(i+1)/16,4,np.arange(M),np.zeros(M),np.full(M,np.inf))
        if i%4==3:print('coverage',i+1,tested,flush=True)
    assert leaves[0]['left']==0 and leaves[-1]['right']==1 and all(x['right']==y['left'] for x,y in zip(leaves,leaves[1:]))
    write(OUT/'original_bound_linear_followup.csv',leaves)
    r=dict(depth10_nonseparated=dict(counts),old_intervals=trace,
           unresolved_after=[v for v in leaves if v['unresolved']],tiles=len(leaves),
           deepest=max(v['depth'] for v in leaves),operators=tested)
    save('original_bound',r);print(r,flush=True)
if __name__=='__main__':run()
