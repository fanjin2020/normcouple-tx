"""Numerical interval enclosures for the normalized geometric composition path."""
import csv
import gzip
import math
import os
import time
from types import SimpleNamespace


for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","GOTO_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np

EPS=np.finfo(float).eps
def check(ok,msg):
    if not ok:raise ValueError(msg)
def fro(A):return np.sqrt(np.sum(A*A,axis=(-2,-1)))
def tr(A):return np.swapaxes(A,-2,-1)
def cat(C,F):return np.column_stack((C,F[:,:-1]))
class Split(Exception):pass

class Curve:
    def __init__(self,A,B):
        check(np.min(A)>0 and np.min(B)>0 and A.shape==B.shape,"Positive endpoints required")
        check(all(np.max(abs(v.sum(1)-1))<1e-12 for v in (A,B)),"Invalid composition")
        self.A=A;self.B=B;self.logA=np.log(A)
        rates=np.log(B)-self.logA
        self.u=rates-((rates.max(1)+rates.min(1))/2)[:,None]
        self.r=np.abs(self.u).max(1,keepdims=True)
    def at(self,t):
        logv=self.logA+t*self.u
        v=np.exp(logv-logv.max(1,keepdims=True))
        return v/v.sum(1,keepdims=True)
    def polynomial(self,c,h):
        f=self.at(c)
        den=[None];co=[f]
        for j in range(1,4):
            n=f*self.u**j/math.factorial(j);den.append(n.sum(1,keepdims=True))
            co.append(n-sum(den[k]*co[j-k] for k in range(1,j+1)))
        K=[1.]
        for j in range(1,5):K.append(1/math.factorial(j)+sum(K[j-k]/math.factorial(k) for k in range(1,j+1)))
        remain=K[4]*(h*self.r)**4*np.minimum(1.,f*np.exp(2*h*self.r))
        return co,remain

def operator(C,curve,c,h):
    """Rows through cubic order plus uniform l2 operator remainders (full and delete-one)."""
    co,entry=curve.polynomial(c,h);Z=np.zeros_like(C)
    ds=[cat(C if j==0 else Z,F) for j,F in enumerate(co)]
    stack=np.column_stack((ds[0],*[a[:,C.shape[1]:] for a in ds[1:]]))
    # Column rescaling changes neither the polynomial nor its joint subspace.
    scale=np.linalg.norm(stack,axis=0);stack=stack/np.where(scale>0,scale,1)
    U,sv,_=np.linalg.svd(stack,full_matrices=False)
    U=U[:,sv>max(stack.shape)*EPS*sv[0]]
    u=np.vstack((np.zeros(U.shape[1]),U));aa=np.sum(u*u,axis=1)
    if aa.max()>=1-1e-8:raise Split("delete-one joint leverage")
    sq=np.sqrt(1-aa)
    I=np.eye(U.shape[1]);outer=u[:,:,None]*u[:,None,:]
    S=I-outer/(1+sq)[:,None,None];Si=I+outer/(sq*(1+sq))[:,None,None]
    coords=[U.T@D for D in ds]
    miss=sum(h**j*np.linalg.norm(D-U@T) for j,(D,T) in enumerate(zip(ds,coords)))
    T=[S@x for x in coords]
    Q,R=np.linalg.qr(T[0],mode="reduced");kappa=np.linalg.cond(R)
    if not np.all(np.isfinite(kappa)) or kappa.max()>1e9:raise Split("rank")
    ri=np.linalg.inv(R);ell=ri[:,1:2,:];ellnorm=np.linalg.norm(ell[:,0],axis=1)
    G=[Q]+[T[j]@ri for j in range(1,4)]
    rho=sum(h**j*fro(G[j]) for j in range(1,4))
    # A spectral norm is bounded by its Frobenius norm. Deleting a row is a contraction.
    eta=np.linalg.norm(entry[:,:-1])*fro(ri[:,C.shape[1]:,:])+miss*fro(ri)
    eta+=128*EPS*(1+kappa)
    if (rho+eta).max()>=1-1e-8:raise Split("rank over interval")
    H=[None]+[sum(tr(G[j])@G[k-j] for j in range(4) if 0<=k-j<=3) for k in range(1,7)]
    b=[tr(Q)]
    for k in range(1,4):b.append(tr(G[k])-sum(H[j]@b[k-j] for j in range(1,k+1)))
    rem=sum(h**k*fro(sum(H[j]@b[k-j] for j in range(1,7) if 0<=k-j<=3)) for k in range(4,10))
    gap=1-rho;truegap=gap-eta
    tail=ellnorm*(rem/gap**2+eta*(1/(gap*truegap)+1/truegap**2))
    tail+=4096*EPS*(1+kappa)*(1+ellnorm)
    coeff=np.stack([((ell@v)@Si)[:,0,:] for v in b])
    adj=np.sum(coeff*u[None,:,:],axis=2)
    return U,(coeff,adj,tail,float(np.max(rho+eta)),float(np.max(kappa)))

def actual(model,curve,C,t):
    D=cat(C,curve.at(t));Q,R=np.linalg.qr(D,mode="reduced")
    e=np.zeros(R.shape[0]);e[1]=1;row=np.linalg.solve(R.T,e)
    qt=Q.T@model.Y;a=Q@row;h=(Q**2).sum(1)
    res=model.Y-Q@qt;np.square(res,out=res)
    se=np.sqrt((a/(1-h))**2@res)
    check(se.min()>EPS and np.all(np.isfinite(se)) and h.max()<1-1e-9,"Invalid point fit")
    return abs(row@qt)/se

def run(m, inputs, linear, out):
    import core, intervals
    from cert_output import save_certificate
    def loadf(n):return np.array([[float(v) for v in list(x.values())[1:]] for x in core.read(inputs/n)])
    curve=Curve(loadf("A.csv"),loadf("B.csv"));C=m.D[:,:m.nc]
    m.statistic=lambda t:actual(m,curve,C,t)
    t0=time.perf_counter(); tracker=core.observed_grid(m,101);size=len(m.genes)
    yes=np.ones(size,bool);ever=np.zeros(size,bool);leaves=[];nops=0;failed=0;rho=0.;kappa=0.
    def visit(a,b,depth,ix,lo,hi):
        nonlocal nops,failed,rho,kappa
        mid=(a+b)/2;h=(b-a)/2
        try:
            U,op=operator(C,curve,mid,h);nops+=1;rho=max(rho,op[-2]);kappa=max(kappa,op[-1])
            y=m.Y if len(ix)==size else np.ascontiguousarray(m.Y[:,ix])
            ctx=SimpleNamespace(UY=U.T@y,model=SimpleNamespace(Y=y,yn=m.yn[ix]))
            L,H=intervals.JointDesign.bounds(ctx,op,np.arange(len(ix)),h)
            lo=lo.copy();hi=hi.copy()
            lo[ix]=np.maximum(lo[ix],L);hi[ix]=np.minimum(hi[ix],H)
            check(np.all(lo<=hi),"Disjoint parent/child enclosures")
        except Split:
            failed+=1
            if depth<10:
                visit(a,mid,depth+1,ix,lo,hi);visit(mid,b,depth+1,ix,lo,hi);return
        must=core.step(lo,m.crit+m.pad);poss=core.step(hi,m.crit-m.pad)
        check(np.all(~must|poss),"Invalid BH bounds")
        candidate=np.where(tracker.baseline,~must,poss)&~tracker.flips()
        if candidate.any():
            tracker.fit(mid);candidate &= ~tracker.flips()
            check(not np.any(candidate&~(poss&~must)),"Witness and bound incompatible")
        if candidate.any() and depth<10:
            active=np.flatnonzero(poss&~must)
            visit(a,mid,depth+1,active,lo,hi);visit(mid,b,depth+1,active,lo,hi)
        else:
            yes[:]&=must;ever[:]|=poss
            leaves.append((a,b,np.packbits(must,bitorder="little"),np.packbits(poss,bitorder="little"),
                           lo[m.probes],hi[m.probes]))
    for i in range(16):
        visit(i/16,(i+1)/16,4,np.arange(size),np.zeros(size),np.full(size,np.inf))
        print("Completed tiles",i+1,"/ 16",flush=True)
    check(leaves[0][0]==0 and leaves[-1][1]==1 and all(l[1]==r[0] for l,r in zip(leaves,leaves[1:])),"Incomplete cover")
    check(not np.any(yes&np.isfinite(tracker.no)) and not np.any(~ever&np.isfinite(tracker.yes)),"Contradictory certificate")
    diag=dict(leaves=len(leaves),operators=nops,split_failures=failed,actual_fits=len(tracker.times),
              maximum_radius=rho,maximum_condition=kappa,numerical_seconds=time.perf_counter()-t0)
    save_certificate(out,m,tracker,yes,~ever,leaves,diag)
    with gzip.open(linear/"gene_classes.csv.gz","rt") as f:lin=list(csv.DictReader(f))
    check([g["gene"] for g in lin]==m.genes,"Linear gene alignment")
    lj=np.array([g["class"] for g in lin]);gj=np.select([yes,~ever,tracker.flips()],["always_selected","never_selected","witnessed"],default="unresolved")
    certified=np.isin(lj,["always_selected","never_selected"])&(lj==gj)
    any_switch=(lj=="witnessed")|(gj=="witnessed");unknown=~(certified|any_switch)
    check(not np.any(certified&any_switch),"Contradictory combined states")
    cls=np.select([certified,any_switch],["stable_on_both","witnessed_on_either"],default="joint_unresolved")
    with gzip.open(out/"both_paths.csv.gz","wt",encoding="utf8",newline="") as f:
        wr=csv.writer(f);wr.writerow(["gene","linear","logratio","two_paths"]);wr.writerows(zip(m.genes,lj,gj,cls))
    hidden=tracker.baseline==tracker.end;ls=lj=="witnessed";gs=gj=="witnessed"
    def num(x):return int(np.sum(x))
    totals=[]
    for tag,j in (("linear",lj),("logratio",gj)):
        switch=j=="witnessed"
        totals.append(dict(path=tag,always_selected=num(j=="always_selected"),never_selected=num(j=="never_selected"),witnessed=num(switch),
                 unresolved=num(j=="unresolved"),hidden_entries=num(switch&hidden&~tracker.baseline),hidden_exits=num(switch&hidden&tracker.baseline)))
    core.write(out/"path_totals.csv",totals)
    joint=dict(family=size,both_stable=num(certified),both_selected=num(certified&tracker.baseline),both_excluded=num(certified&~tracker.baseline),
               switch_on_either=num(any_switch),joint_unresolved=num(unknown),switch_on_both=num(ls&gs),
               hidden_on_either=num((ls|gs)&hidden),hidden_on_both=num(ls&gs&hidden))
    core.write(out/"joint_totals.csv",[joint])
    print(totals,joint,diag,flush=True)
