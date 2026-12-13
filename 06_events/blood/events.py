"""Enclose BH ranks, then isolate a single local trigger when the rank jump is unique."""
from inputs import *
from dataclasses import dataclass,asdict
import time
def rank(scores,crit,offset=0):
    # crit[k-1] is decreasing. offset genes already pass every possible active rank.
    ok=np.flatnonzero(np.sort(scores)[::-1]>=crit[offset:offset+len(scores)])
    return int(offset+ok[-1]+1) if len(ok) else offset
@dataclass
class Event:
    left:float
    right:float
    direction:int
    old:int
    new:int
    trigger:int
    genes:list
class Search:
    """Inputs are nonnegative numerator/positive denominator, or A with unit B.
    err and derr are uniform value and derivative errors in block coordinate u.
    """
    def __init__(self,A,B,err,derr,crit,ce,ids=None,offset=0,center=.5,half=.5):
        self.a=A;self.b=B
        self.ea,self.eb=err
        self.da,self.db=derr
        self.c=crit;self.ce=ce
        self.ids=np.arange(A.shape[1]) if ids is None else ids
        self.offset=offset;self.center=center;self.half=half
        self.j=np.arange(A.shape[0],dtype=float)
        self.a2=(self.j*(self.j-1))@abs(A)
        self.b2=(self.j*(self.j-1))@abs(B)
    def time(self,u):return self.center+self.half*u
    def enclosure(self,l,r):
        m=(l+r)/2;h=(r-l)/2
        t=np.power(m,self.j)
        dt=self.j*np.r_[0,t[:-1]]
        a,b=t@self.a,t@self.b
        da,db=dt@self.a,dt@self.b
        ae=self.ea+h*(abs(da)+h*self.a2*.5)
        be=self.eb+h*(abs(db)+h*self.b2*.5)
        if np.any(b-be<=0):return None
        # Scores are squared t statistics except in the unit-denominator test fixtures.
        low=(a-ae)/(b+np.where(a-ae>=0,be,-be))
        high=(a+ae)/(b-np.where(a+ae>=0,be,-be))
        lo=rank(low,self.c+self.ce,self.offset)
        hi=rank(high,self.c-self.ce,self.offset)
        assert lo<=hi
        if lo==hi:return False
        yes=(low>=self.c[lo-1]+self.ce[lo-1]) if lo else np.zeros(len(low),bool)
        possible=high>=self.c[hi-1]-self.ce[hi-1]
        assert yes.sum()==lo-self.offset and possible.sum()==hi-self.offset and np.all(~yes|possible)
        k=hi-1
        always_high=low>=self.c[k]+self.ce[k]
        unsure=np.flatnonzero(possible&~always_high)
        if len(unsure)!=1:return None
        if hi>lo+1:
            # No intermediate BH rank can be feasible anywhere in the bracket.
            best=np.sort(high)[::-1]
            if np.any(best[lo-self.offset:hi-1-self.offset]>=self.c[lo:hi-1]-self.ce[lo:hi-1]):return None
        i=unsure[0];c=self.c[k]
        grad=da[i]-c*db[i]
        dg=self.da[i]+abs(c)*self.db[i]+h*(self.a2[i]+abs(c)*self.b2[i])+self.ce[k]*(abs(db[i])+self.db[i]+h*self.b2[i])
        if abs(grad)<=dg:return None
        j=self.ids[i]
        crew=self.ids[possible&~yes].tolist()
        assert j in crew and len(crew)==hi-lo
        return int(j),i,crew,lo,hi,1 if grad>0 else -1
    def sign(self,x,i,k):
        t=np.power(x,self.j)
        a=t@self.a[:,i];b=t@self.b[:,i]
        v=a-self.c[k]*b
        e=self.ea[i]+abs(self.c[k])*self.eb[i]+self.ce[k]*(abs(b)+self.eb[i])
        return 1 if v>e else (-1 if v< -e else 0)
    def solve(self,tol=1e-8,max_nodes=50000):
        if tol<=0 or max_nodes<1:raise ValueError('invalid bracket or search limit')
        found=[];gaps=[];nodes=0
        def emit(l,r,box):
            j,i,crew,lo,hi,d=box
            f=lambda x:self.sign(x,i,hi-1)*d
            left,right=f(l),f(r)
            if left==1 or right==-1:return True
            if not (left==-1 and right==1):return False
            while (r-l)*self.half>tol:
                m=(l+r)/2;v=f(m)
                if v>0:r=m
                elif v<0:l=m
                else:
                    x,y=(l+m)/2,(m+r)/2
                    if f(x)!=-1 or f(y)!=1:return False
                    l,r=x,y
            old,new=(lo,hi) if d==1 else (hi,lo)
            found.append(Event(self.time(l),self.time(r),d,old,new,j,crew))
            return True
        def visit(l,r,depth):
            nonlocal nodes
            nodes+=1
            z=self.enclosure(l,r)
            if z is False:return
            if z is not None and emit(l,r,z):return
            if (r-l)*self.half<=tol/2 or depth>=42 or nodes>=max_nodes:
                if gaps and gaps[-1][1]==l:gaps[-1][1]=r
                else:gaps.append([l,r])
                return
            m=(l+r)/2
            visit(l,m,depth+1);visit(m,r,depth+1)
        visit(-1.,1.,0)
        unresolved=[]
        for l,r in gaps:
            z=self.enclosure(l,r)
            if z is False or (z is not None and emit(l,r,z)):continue
            unresolved.append((self.time(l),self.time(r)))
        return sorted(found,key=lambda e:e.left),unresolved,nodes
def response_model(mid,rad,tail,Y,crit,ce,c,h):
    # Dense sweeps use float64 outward guards for dot products, not interval BLAS.
    ops=np.abs(mid).sum(axis=0)
    err=rad.sum(axis=0)+tail+1e-13*ops
    wy=mid[0]@Y
    delta=(abs(mid[1:]).sum(axis=0)+err)@abs(Y)
    delta=delta*(1+1e-12)+1e-15
    low=np.maximum(0,abs(wy)-delta)
    high=abs(wy)+delta
    slo=(low[0]/np.linalg.norm(high[1:],axis=0))**2
    den=np.linalg.norm(low[1:],axis=0)
    shi=np.divide(high[0],den,out=np.full_like(den,np.inf),where=den>0)**2
    slo=np.maximum(0,slo*(1-1e-12)-1e-15)
    shi=shi*(1+1e-12)+1e-15
    k=rank(slo,crit+ce);j=rank(shi,crit-ce)
    guaranteed=slo>=crit[k-1]+ce[k-1] if k else np.zeros(len(slo),bool)
    poss=shi>=crit[j-1]-ce[j-1] if j else np.zeros(len(shi),bool)
    assert k==guaranteed.sum() and j==poss.sum() and np.all(~guaranteed|poss)
    ix=np.flatnonzero(poss&~guaranteed)
    y=Y[:,ix]
    W=mid@y
    M=abs(W).sum(axis=0)
    errors=err@abs(y)*(1+1e-12)+1e-17
    n=len(mid)
    coefs=np.zeros((2*n-1,2,len(ix)))
    for i in range(n):
        for j in range(n):
            prod=W[i]*W[j]
            coefs[i+j,0]+=prod[0]
            coefs[i+j,1]+=prod[1:].sum(axis=0)
    # Product remainder and evaluation guards; bound the derivative by degree times the absolute product errors.
    delta=errors*(2*M+errors)+2e-13*M**2+1e-26
    er=np.array([delta[0],delta[1:].sum(axis=0)])*(1+1e-12)
    model=Search(coefs[:,0],coefs[:,1],er,(2*n+1)*er,crit,ce,ix,k,c,h)
    return model,guaranteed,poss
def full_search(kind,num,order,targets):
    from blocks import path,sign
    d=Data(kind)
    crit=d.crit**2
    ce=(2*d.crit+1)*1.1e-11
    sig=sign()
    report={tol:dict(events=[],gaps=[],nodes=0) for tol in targets}
    t0=time.perf_counter();sizes=[]
    for i in range(num):
        with np.load(path(kind,i,num,order)) as z:
            assert str(z['sig'])==sig
            op=[z[a] for a in ['mid','rad','tail']]
        s,must,may=response_model(*op,d.Y,crit,ce,(i+.5)/num,.5/num)
        sizes.append(len(s.ids))
        for tol in targets:
            events,gaps,nodes=s.solve(tol)
            r=report[tol]
            r['events'].extend([asdict(e) for e in events])
            r['gaps'].extend(gaps);r['nodes']+=nodes
    for tol,r in report.items():
        r['tol']=tol;r['num']=num;r['max_active']=max(sizes);r['order']=order
        name=kind+'_'+str(tol)
        save(name,r)
        print(name, 'events',len(r['events']),'unresolved',len(r['gaps']),'nodes',r['nodes'],'max active',max(sizes),'time both',time.perf_counter()-t0,flush=True)
if __name__=='__main__':
    for kind,num in [('refit',64),('linear',32)]:full_search(kind,num,11,[5e-8,5e-9])
