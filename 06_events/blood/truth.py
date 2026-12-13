"""Falsification tests: exact rank events (no grid used to construct answers)."""
from events import Search, Event, np, pd, save, OUT
from fractions import Fraction as Q
from math import comb
import random
GRIDS=[2,5,21,41,101,201]
def evaluate(poly,t):
    acc=Q(0)
    for c in reversed(poly):acc=acc*t+c
    return acc
def product(a,b):
    ret=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):ret[i+j]+=x*y
    return ret
def fixed(q):
    # q = raw p / (alpha / m); count tests with q <= k, without sorting.
    for k in range(len(q),0,-1):
        s={i for i,x in enumerate(q) if x<=k}
        if len(s)>=k:
            assert len(s)==k
            return s
    return set()
def transform(poly):
    return [sum(Q(comb(i,j),2**i)*poly[i] for i in range(j,len(poly))) for j in range(len(poly))]
def fixture(m,base,n,roots,direction=1,tie=False):
    # All potential entrants stay strictly above k-1; all blockers are always above m.
    k=base+n
    z=[Q(direction,2)]
    for x in roots:z=product(z,[-x,Q(1)])
    z[0]+=k
    ps=[[Q(1,4)] for _ in range(base)]+[[Q(k)-Q(1,3)] for _ in range(n-1)]+[z]+[[Q(m+1)] for _ in range(m-k)]
    if tie:ps[base]=z
    random.Random(m+base+n).shuffle(ps)
    return ps,sorted(set(roots))
def varying(seed,m,spread=1):
    gen=random.Random(seed)
    # Independently enumerate all affine raw p / critical-rank equalities, including irrelevant ranks.
    ps=[[Q(1,4)]]
    for j in range(m-1):
        l=Q(gen.randrange(10,1021),1009)*m*spread
        r=Q(gen.randrange(10,1021),1013)*m*spread
        ps.append([l,r-l])
    roots=set()
    for a,b in ps[1:]:
        for k in range(1,m+1):
            x=(k-a)/b
            if 0<x<1:roots.add(x)
    return ps,sorted(roots)
def grid(state,n):
    a=state(Q(0));total=0;changes=0;distinct=set()
    for i in range(1,n):
        x=state(Q(i,n-1));diff=a^x
        total+=len(diff);changes+=int(bool(diff));distinct|=diff;a=x
    return dict(steps_with_changes=changes,observed_transitions=total,switching_genes=len(distinct))
def oracle(ps,roots):
    def p(t):return [evaluate(y,t) for y in ps]
    def state(t):return fixed(p(t))
    ans=[];previous=state(Q(0))
    for i,x in enumerate(roots):
        v=state(x)
        nxt=state((x+(roots[i+1] if i+1<len(roots) else Q(1)))/2)
        if previous!=nxt or v!=nxt:
            H=max(len(previous),len(v),len(nxt))
            assert len(v)==H
            indices=[j for j,xj in enumerate(p(x)) if xj==H]
            assert indices
            ans.append((x,len(previous),len(nxt),indices,sorted(previous^nxt),sorted(previous^v)))
        previous=nxt
    assert state(Q(1))==previous
    return ans,state
def detect(ps,tol,max_nodes=50000):
    m=len(ps);D=max(map(len,ps))
    A=np.zeros((D,m));B=np.zeros_like(A);B[0]=1.
    for j,p in enumerate(ps):A[:len(p),j]=-np.array(transform(p),float)
    A[0]+=2*m
    err=np.zeros((2,m));err[0]=32*np.finfo(float).eps*(np.abs(A).sum(axis=0)+2*m)
    return Search(A,B,err,D*err,2*m-np.arange(1,m+1),np.zeros(m)).solve(tol,max_nodes=max_nodes)
def ball_retry(ps,tol,max_nodes=50000):
    from verify import arb,arb_poly,isolate
    pairs=[];m=len(ps)
    for p in ps:
        q=arb_poly([arb(v.numerator)/v.denominator for v in transform(p)])
        pairs.append((arb_poly([2*m])-q,arb_poly([1])))
    C=[arb(2*m-k) for k in range(1,m+1)]
    ev,unc,nodes=isolate(pairs,0,np.arange(m),C,1,0,tol,max_nodes)
    return [Event(**v) for v in ev],unc,nodes
def run():
    cases=[
        ('stable',fixture(12,3,4,[])),
        ('empty',fixture(8,0,1,[])),
        ('rise',fixture(13,0,1,[Q(397,1000)],-1)),
        ('fall',fixture(13,3,1,[Q(513,1000)])),
        ('cascade17',fixture(23,2,17,[Q(5,18),Q(11,17)])),
        ('drop_and_restore',fixture(27,6,12,[Q(2,7),Q(3,7)],-1)),
        ('narrow',fixture(10,3,5,[Q(3321,10000),Q(3322,10000)])),
        ('narrow_exit',fixture(16,4,8,[Q(1251,10000),Q(1252,10000)],-1)),
        ('recurrent',fixture(12,1,7,[Q(k,1000) for k in (101,226,497,501)])),
        ('midpoint_root',fixture(12,1,4,[Q(1,2)],-1)),
        ('tie',fixture(12,3,5,[Q(11,29)],tie=True)),
        ('tangent',fixture(8,2,3,[Q(7,16)]*2)),
    ]
    cases+=[('affine_%02d'%i,varying(417+i,19)) for i in range(12)]
    cases+=[('spread_%02d'%i,varying(1301+i,19,Q(7,5))) for i in range(16)]
    store=[];grids=[];detail=[]
    for name,(ps,roots) in cases:
        ans,state=oracle(ps,roots)
        regular=name not in ('tie','tangent')
        expected=sum(len(a[4]) if a[1]!=a[2] else 2*len(a[5]) for a in ans)
        for n in GRIDS:
            metrics=grid(state,n)
            gap=expected-metrics['observed_transitions']
            assert gap>=0
            grids.append(dict(name=name,n=n,regular=regular,truth=expected,missed_transitions=gap,**metrics))
        for tol in (5e-8,5e-9):
            events,unc,nodes=detect(ps,tol)
            fast_n=len(events);fast_gaps=len(unc)
            if unc:
                prior=events
                events,unc,more=ball_retry(ps,tol)
                nodes+=more
                for z in prior:
                    assert any(z.trigger==e.trigger and z.genes==e.genes and z.left<=e.right and e.left<=z.right for e in events)
            matched=set();amb=wrong=wrong_set=extra=miss=0
            for e in events:
                hits=[i for i,a in enumerate(ans) if e.left<=a[0]<=e.right]
                if len(hits)!=1 or hits[0] in matched:
                    extra+=1;continue
                idx=hits[0];matched.add(idx)
                x,a,b,trig,crew,_=ans[idx]
                wrong+=int(trig!=[e.trigger])
                wrong_set+=int((a,b,crew)!=(e.old,e.new,e.genes))
                assert e.right-e.left<=tol
                for place,other in [(e.left,e.right),(e.right,e.left)]:
                    p=[evaluate(z,Q(place)) for z in ps]
                    q=[evaluate(z,Q(other)) for z in ps]
                    assert sorted(fixed(p)^fixed(q))==crew
                    for member in range(len(ps)):
                        y=p.copy();y[member]=q[member]
                        assert fixed(y)==(fixed(q) if member==e.trigger else fixed(p))
            for idx,(x,a,b,trig,crew,touch) in enumerate(ans):
                unresolved=any(l<=x<=r for l,r in unc)
                amb+=unresolved
                miss+=int(not unresolved and idx not in matched)
                if tol==5e-8:
                    detail.append(dict(case=name,exact_t=str(x),old=a,new=b,trigger_candidates=str(trig),
                        changed=str(crew),at_root_vs_before=str(touch),unresolved=unresolved))
            assert not(extra or miss or wrong or wrong_set),(name,extra,miss,wrong,wrong_set)
            if regular:assert len(matched)==len(ans) and not unc,(name,tol,len(matched),len(ans),unc)
            else:assert len(unc)>0 and amb==len(ans) and not events
            store.append(dict(name=name,regular=regular,tol=tol,truth_locations=len(ans),truth_transitions=expected,
                         fast_hits=fast_n,fast_unresolved_regions=fast_gaps,
                         identified=len(matched),uncertain_locations=amb,unresolved_regions=len(unc),missed=miss,
                         extra=extra,wrong_trigger=wrong,wrong_set=wrong_set,nodes=nodes))
    # Test equality over a whole interval. The cap must conserve uncertainty, not fabricate stability.
    qs=[[Q(1,4)],[Q(2)],[Q(9)]]
    e,g,nodes=detect(qs,5e-8,256)
    assert not e and g==[(0.,1.)] and nodes<300
    e,g,nodes=ball_retry(qs,5e-8,256)
    assert not e and g[0][0]==0 and g[-1][1]==1 and nodes<300
    assert all(a[1]==b[0] for a,b in zip(g,g[1:]))
    df=pd.DataFrame(store);gf=pd.DataFrame(grids)
    df.to_csv(OUT/'truth_rank_results.csv',index=False)
    gf.to_csv(OUT/'truth_rank_grids.csv',index=False)
    pd.DataFrame(detail).to_csv(OUT/'truth_rank_oracle.csv',index=False)
    z=df[df.regular&(df.tol==5e-8)]
    out=dict(simple_families=len(z),locations=int(z.truth_locations.sum()),transitions=int(z.truth_transitions.sum()),
        wrong_or_missed=int(df[['missed','extra','wrong_trigger','wrong_set']].sum().sum()),
        simple_uncertain=int(df[df.regular].uncertain_locations.sum()),conservative=['tie','tangent','threshold plateau'],
        fast_gaps_regular={str(t):int(df[df.regular&(df.tol==t)].fast_unresolved_regions.sum()) for t in [5e-8,5e-9]},
        grid_missed=gf[gf.regular].groupby('n').missed_transitions.sum().to_dict())
    save('truth_rank',out);print(out)
if __name__=='__main__':run()
