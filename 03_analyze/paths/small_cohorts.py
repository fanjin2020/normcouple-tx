"""Affine-path enclosures for the blood exposure slope or the within-person renal intercept."""
import csv,gzip,json,sys
from pathlib import Path
import numpy as np
O=Path(sys.argv[2])
def rd(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def step(t,crit):
    ok=np.flatnonzero(np.sort(t)[::-1]>=crit);return t>=crit[ok[-1]] if len(ok) else np.zeros(len(t),bool)
class RankProblem(Exception):pass

def coef_rows(D,E,h,target=1):
    n,k=D.shape;out=np.zeros((4,n+1,n));tail=[];rat=[];cond=[]
    for j in range(n+1):
        keep=np.arange(n)!=j-1 if j else np.ones(n,bool);Q,R=np.linalg.qr(D[keep],mode='reduced');condition=np.linalg.cond(R)
        if not np.isfinite(condition) or condition>1e9:raise RankProblem('rank or conditioning')
        inv=np.linalg.solve(R,np.eye(k));G=E[keep]@inv;ell=inv[target];rho=h*np.linalg.norm(G,2)
        if rho>=1-1e-10:raise RankProblem('subdivide to bound minimum singular value')
        H=Q.T@G+G.T@Q;J=G.T@G;B0=Q.T;B1=G.T-H@B0;B2=-H@B1-J@B0;B3=-H@B2-J@B1
        for v,P in enumerate((B0,B1,B2,B3)):out[v,j,keep]=ell@P
        r=np.linalg.norm(ell)*h**4*(np.linalg.norm(H@B3+J@B2,2)+h*np.linalg.norm(J@B3,2))/(1-rho)**2
        # Numerical widening in addition to the analytic tail; not formal IEEE interval arithmetic.
        r+=64*np.finfo(float).eps*(1+condition)*(1+np.linalg.norm(ell))
        tail.append(r);rat.append(rho);cond.append(condition)
    return out,np.array(tail),max(rat),max(cond)

def bounds(D,E,Y,yn,h,target=1):
    weights,tail,rho,kappa=coef_rows(D,E,h,target);rows=weights@Y; a=rows[:,0];d=rows[:,0:1]-rows[:,1:]
    eb=h*h*abs(a[2])+h**3*abs(a[3])+tail[0]*yn
    bmin=np.maximum(0,np.abs(a[0])-h*abs(a[1])-eb);bmax=abs(a[0])+h*abs(a[1])+eb
    de=h*h*abs(d[2])+h**3*abs(d[3])+(tail[0]+tail[1:,None])*yn
    err=np.linalg.norm(de,axis=0);vv=np.sum(d[1]*d[1],axis=0);vu=np.sum(d[0]*d[1],axis=0)
    t=np.clip(np.divide(-vu,vv,out=np.zeros_like(vv),where=vv>0),-h,h)
    semin=np.maximum(0,np.linalg.norm(d[0]+t*d[1],axis=0)-err);semax=np.maximum(np.linalg.norm(d[0]+h*d[1],axis=0),np.linalg.norm(d[0]-h*d[1],axis=0))+err
    midse=np.linalg.norm(d[0],axis=0);tiny=np.finfo(float).eps
    if np.any((midse<=tiny)&(yn!=0)):raise RankProblem('degenerate HC3 at midpoint')
    low=np.divide(bmin,semax,out=np.zeros_like(bmin),where=semin>tiny);high=np.divide(bmax,semin,out=np.full_like(bmax,np.inf),where=semin>tiny)
    # A structurally zero response has p=1 by the locked rule; it stays in the family.
    low[yn==0]=0;high[yn==0]=0
    mid=np.divide(abs(a[0]),midse,out=np.zeros_like(midse),where=midse>tiny)
    return low,high,mid,rho,kappa

def center_slopes(Y):
    if not np.all(np.isfinite(Y)):raise ValueError("Nonfinite slope response")
    flat=np.ptp(Y,axis=0)==0
    Y-=Y.mean(0)
    # A repeated nonzero float need not subtract to exact zero at machine precision.
    Y[:,flat]=0.
    return Y

def cohort(prepared,set):
    pr=prepared/set;s=rd(pr/'samples.csv');P=[rd(pr/f'fractions_{k}.csv') for k in 'ab'];assert all([r['sample_id'] for r in x]==[r['sample_id'] for r in s] for x in P)
    with gzip.open(pr/'expression.csv.gz','rt') as f:
        q=csv.reader(f);head=next(q);raw=list(q)
    assert head[1:]==[r['sample_id'] for r in s];ids=[r[0] for r in raw];Y=center_slopes(np.array([r[1:] for r in raw],float).T.copy());n,m=Y.shape
    C=np.column_stack([np.ones(n)]+[[float(r[k]) for r in s] for k in ['exposure']+[x for x in s[0] if x.startswith('cov_')]])
    fs=[np.array([[float(r[c]) for c in list(p[0])[1:-1]] for r in p]) for p in P];D=np.c_[C,fs[0]];E=np.c_[np.zeros_like(C),fs[1]-fs[0]]
    return certify(set,ids,D,E,Y,target=1)

def renal_cohort():
    set='renal16';s=rd(O/'renal_pair_compositions.csv')
    with gzip.open(O/'renal_paired_expression.csv.gz','rt') as f:
        q=csv.reader(f);head=next(q);raw=list(q)
    assert head[1:]==[f'pair{i+1}' for i in range(len(s))]
    ids=[r[0] for r in raw];Y=np.array([r[1:] for r in raw],float).T.copy()
    A,B=(np.array([[float(r[k+'_'+c]) for c in ('N','L')] for r in s]) for k in ('A','B'))
    D=np.c_[np.ones(len(s)),A];E=np.c_[np.zeros(len(s)),B-A]
    # Target is the paired intercept, so response centering would change the estimand.
    return certify(set,ids,D,E,Y,target=0)

def certify(set,ids,D,E,Y,target):
    m=len(ids);yn=np.linalg.norm(Y,axis=0)
    assert len(frozenset(ids))==m and Y.shape==(len(D),m)
    ts=np.array([float(r['t']) for r in rd(O/f'{set}_oracle_grid.csv')]);oracle=np.fromfile(O/f'{set}_oracle_t.bin',dtype='<f8').reshape((len(ts),m));crit=np.fromfile(O/f'{set}_bh_critical.bin',dtype='<f8');assert len(crit)==m
    assert ts[0]==0 and ts[-1]==1 and np.all(np.diff(ts)>0)
    baseline=step(oracle[0],crit); opposite_at=np.full(m,np.inf)
    seen=np.zeros(m,bool);miss=np.zeros(m,bool);first_yes=np.full(m,np.nan);first_no=first_yes.copy()
    def observe(t,hit):
        first_yes[~seen&hit]=t;first_no[~miss&~hit]=t;seen[:]|=hit;miss[:]|=~hit
        diff=hit!=baseline;opposite_at[diff]=np.minimum(opposite_at[diff],t)
    for t,tt in zip(ts,oracle):observe(t,step(tt,crit))
    levels=[]
    for L in (16,32,64,128):
        always=np.ones(m,bool);possible=np.zeros(m,bool);checks=0;maxrho=0.;maxcond=0.;worst=0.;complete=True;first_possible=np.ones(m)
        for j in range(L):
            h=.5/L;c=(j+.5)/L
            try:lo,hi,mid,rho,cond=bounds(D+c*E,E,Y,yn,h,target)
            except RankProblem:
                complete=False;break
            maxrho=max(maxrho,rho);maxcond=max(maxcond,cond);alp=step(lo,crit);pos=step(hi,crit)
            assert not np.any(alp&~pos);always&=alp;possible|=pos;observe(c,step(mid,crit));which=np.flatnonzero((ts>=j/L)&(ts<=(j+1)/L))
            candidate=np.where(baseline,~alp,pos);first_possible[candidate]=np.minimum(first_possible[candidate],j/L)
            for i in which:
                gap=max(float(np.max(lo-oracle[i])),float(np.max(oracle[i]-hi)));
                if gap>1e-9:raise ArithmeticError(f'R fit outside interval: {gap}')
                worst=max(worst,gap);checks+=m
        if not complete:
            if L==128:raise RankProblem('No rank certificate with allowed budget')
            continue
        flip=seen&miss;undecided=possible&~always&~flip
        assert not np.any(always&miss) and not np.any(~possible&seen);assert (always.sum()+(~possible).sum()+flip.sum()+undecided.sum())==m
        item=dict(cohort=set,subintervals=L,always=int(always.sum()),never=int((~possible).sum()),witnessed=int(flip.sum()),undetermined=int(undecided.sum()),genes=m,R_checks=checks,max_rho=maxrho,max_condition=maxcond,max_oracle_violation=worst)
        levels.append(item);print(item,flush=True)
        if not undecided.any():break
    with gzip.open(O/f'{set}_continuous_witness.csv.gz','wt',newline='') as f:
        assert np.array_equal(np.isfinite(opposite_at),flip) and np.all(first_possible<=opposite_at+1e-12)
        w=csv.writer(f);w.writerow(['gene','class','observed_selected_t','observed_not_selected_t','baseline_selected','first_switch_lower','first_switch_witness_upper']);w.writerows(zip(ids,np.select([always,~possible,flip],['always','never','switch'],'unresolved'),first_yes,first_no,baseline.astype(int),first_possible,np.where(flip,opposite_at,np.nan)))
    return levels


if __name__=="__main__":
    if sys.argv[1]=="renal":key="continuous_renal";levels=renal_cohort()
    elif sys.argv[1]=="blood":key="continuous_checks";levels=[v for label in ("all59","shared_flowcell47") for v in cohort(Path(sys.argv[3]),label)]
    else:raise ValueError("Specify blood or renal")
    (O/(key+".json")).write_text(json.dumps(levels,indent=2))
