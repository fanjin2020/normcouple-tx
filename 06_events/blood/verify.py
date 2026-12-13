import os
"""Second, independent interval verifier: exact small integer dots, then Arb on every active score."""
from blocks import *
from flint import arb_poly
from events import rank,Event,asdict
from math import nextafter,inf
def coarse(mid,rad,tail,Y,C):
    # Binary powers of two retain the exact input values under scaling.
    # Products and all partial sums are integers below 2**53, including signed dot products.
    assert Y.min()>=0
    L=np.floor(Y*2**19)
    q=2**25
    rest=np.ceil(q*(abs(mid[2:]).sum(axis=0)+rad.sum(axis=0)+tail)*(1+1e-12))+1
    def idot(A,B):
        assert (abs(A).sum(axis=1).max()+100)*(abs(B).max()+1)<2**53
        return A@B
    def dot(x):
        F=np.floor(q*x)
        # floor(A)*floor(Y) + floor(A)*dy + floor(Y)*da + da*dy
        t=idot(F,L)
        return (t+np.minimum(F,0).sum(axis=1)[:,None],
                t+np.maximum(F,0).sum(axis=1)[:,None]+L.sum(axis=0)+59)
    x,y=dot(mid[0]);p,r=dot(mid[1])
    h=np.maximum(abs(p),abs(r))+idot(rest,L+1)
    assert max(abs(x).max(),abs(y).max())+h.max()<2**53
    x,y=x-h,y+h
    lo=np.maximum(0,np.maximum(x,-y));hi=np.maximum(abs(x),abs(y))
    def squares(v,to):
        S=np.nextafter(v*v,to)
        z=np.zeros(S.shape[1])
        for s in S[1:]:z=np.nextafter(z+s,to)
        return S[0],z
    bl,vl=squares(lo,0.);bh,vh=squares(hi,np.inf)
    assert np.min(vl)>0
    lower=np.nextafter(bl/vh,0.);upper=np.nextafter(bh/vl,np.inf)
    k=rank(lower,C[1]);j=rank(upper,C[0])
    yes=lower>=C[1,k-1] if k else np.zeros(len(lower),bool)
    may=upper>=C[0,j-1] if j else np.zeros(len(upper),bool)
    assert k==yes.sum() and j==may.sum() and np.all(~yes|may)
    return k,np.flatnonzero(may&~yes)
def polynomials(mid,rad,tail,Y):
    yy=matrix(Y)
    W=[]
    for mm,rr in zip(mid,rad):
        w=arb_mat(60,59,[arb(float(a),float(b)) for a,b in zip(mm.flat,rr.flat)])
        W.append((w*yy).tolist())
    rem=arb_mat(60,59,[arb(0,float(r)) for r in tail.flat])
    W.append((rem*yy).tolist())
    pairs=[]
    for j in range(Y.shape[1]):
        vs=[]
        for i in range(60):
            f=arb_poly([w[i][j] for w in W])
            vs.append(f*f)
        pairs.append((vs[0],sum(vs[1:],arb_poly([]))))
    return pairs
def isolate(pairs,offset,ids,C,num,idx,tol=1e-9,max_nodes=50000):
    if tol<=0 or max_nodes<1:raise ValueError('invalid bracket or search limit')
    n=len(ids)
    events=[];unc=[];count=0
    def u2t(u):return (idx+(u+1)*.5)/num
    def visit(l,r,depth):
        nonlocal count
        count+=1
        if not n:return
        X=arb((l+r)*.5,(r-l)*.5)
        vals=[(p(X),q(X)) for p,q in pairs]
        if all(v>0 for _,v in vals):
            pos=[a/v for a,v in vals]
            maybe=offset;fixed=offset;feas=[];part=[]
            for k in range(offset+1,offset+n+1):
                inside={i for i,v in enumerate(pos) if v>C[k-1]}
                possible={i for i,v in enumerate(pos) if not v<C[k-1]}
                if len(inside)+offset>=k:fixed=k;part=inside
                if len(possible)+offset>=k:maybe=k;feas.append(k);M=possible;F=inside
            if fixed==maybe:return
            if fixed==offset:part=set()
            if len(M-F)==1 and len([k for k in feas if k>fixed])==1:
                i=next(iter(M-F))
                b,v=pairs[i]
                g=b-v*C[maybe-1]
                der=g.derivative()(X)
                if der>0 or der<0:
                    d=1 if der>0 else -1
                    if g(arb(l))*d>0 or g(arb(r))*d<0:return
                    if g(arb(l))*d<0 and g(arb(r))*d>0:
                        x,y=l,r
                        while u2t(y)-u2t(x)>tol:
                            a=(x+y)*.5
                            diff=g(arb(a))*d
                            if diff>0:y=a
                            elif diff<0:x=a
                            else:
                                xx,yy=(a+x)*.5,(a+y)*.5
                                if g(arb(xx))*d<0 and g(arb(yy))*d>0:x,y=xx,yy
                                else:break
                        if u2t(y)-u2t(x)<=tol:
                            assert len(M)+offset==maybe and len(part)+offset==fixed and i in M-part
                            old,new=(fixed,maybe) if d>0 else (maybe,fixed)
                            events.append(asdict(Event(u2t(x),u2t(y),d,old,new,int(ids[i]),sorted(int(ids[x]) for x in M-part))))
                            return
        if depth>=33 or u2t(r)-u2t(l)<tol*.25 or count>=max_nodes:
            unc.append([u2t(l),u2t(r)]);return
        m=(l+r)*.5
        visit(l,m,depth+1);visit(m,r,depth+1)
    visit(-1.,1.,0)
    return events,unc,count
def verify(req):
    kind,num,i=req
    tm=time.perf_counter()
    if not hasattr(verify,'d'):
        verify.d=d=Data()
        C=[(arb(float(v))+arb(0,'1e-11'))**2 for v in d.crit]
        verify.C=C
        verify.v=np.array([[nextafter(float(c.lower()),-inf),nextafter(float(c.upper()),inf)] for c in C]).T
        verify.sg=sign()
    d=verify.d
    with np.load(path(kind,i,num,11)) as z:
        assert z['sig'].item()==verify.sg
        args=[z[k] for k in ['mid','rad','tail']]
    k,a=coarse(*args,d.Y,verify.v)
    pairs=polynomials(*args,d.Y[:,a]) if len(a) else []
    ev,unc,n=isolate(pairs,k,a,verify.C,num,i,tol=4e-9)
    return dict(idx=i,active=len(a),offset=k,events=ev,gaps=unc,nodes=n,seconds=time.perf_counter()-tm)
if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=int(os.environ.get('NCT_WORKERS',2))) as pool:
        for kind,num in [('refit',64),('linear',32)]:
            joined=[]
            for z in pool.map(verify,[(kind,num,i) for i in range(num)]):
                joined.append(z)
                if z['idx']%8==0:print(kind,z['idx'],z['active'],z['nodes'],round(z['seconds'],3),flush=True)
            save(kind+'_verify',joined)
            print(kind,'isolated',sum(len(z['events']) for z in joined),'unresolved',sum(len(z['gaps']) for z in joined),flush=True)
