"""Re-bracket independently using the wider floating, mean-value search on the same stored jets."""
from search import *
def guarded(ps,which):
    ys=[p[which].coeffs() for p in ps]
    deg=max(len(x) for x in ys)
    mid=np.zeros((deg,len(ps)))
    err=np.zeros(len(ps))
    for j,co in enumerate(ys):
        for k,x in enumerate(co):
            mid[k,j]=float(x.mid());err[j]+=float(x.rad())
    err=(err+np.sum(abs(mid),axis=0)*2.0e-14+1e-34)*1.0000001
    return mid,err
def eq(a,b):
    return a.trigger==b['trigger'] and a.genes==b['genes'] and a.old==b['old'] and a.new==b['new'] and a.left<=b['right'] and a.right>=b['left']
def run(kind):
    d=Data(kind);ce=(2*d.crit+1)*1.1e-11
    results=[];missing=[];total=0
    for z in iterblocks(kind):
        ids=np.array(z['ids']);i=z['i'];n=z['n']
        if not len(ids):continue
        ps=[decode(p) for p in z['polys']]
        A,E=guarded(ps,0);B,H=guarded(ps,1)
        deg=max(len(A),len(B))
        add=lambda a:np.pad(a,((0,deg-len(a)),(0,0)))
        err=np.stack([E,H])
        solver=Search(add(A),add(B),err,deg*err,d.crit**2,ce,ids,z['k'],(i+.5)/n,.5/n)
        ev,gaps,nodes=solver.solve(5e-8,max_nodes=25000)
        old=z['events'];total+=len(old)
        for e in ev:assert sum(eq(e,r) for r in old)==1,(kind,i,e)
        for j,r in enumerate(old):
            if not any(eq(e,r) for e in ev):
                assert any(x<=r['right'] and y>=r['left'] for x,y in gaps)
                missing.append(dict(block=i,event_local=j,trigger=d.genes[r['trigger']]))
        results.append(dict(i=i,n=n,firm=len(old),broad=len(ev),gaps=len(gaps),nodes=nodes))
    return dict(blocks=results,matched=sum(r['broad'] for r in results),total=total,
                unresolved=missing,gaps=sum(r['gaps'] for r in results))
if __name__=='__main__':
    for t in KINDS:
        r=run(t);save(t+'_alternate',r);print(t,{k:v for k,v in r.items() if k!='blocks'},flush=True)
