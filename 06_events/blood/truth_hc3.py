"""Rank truth in a fitted model: n=8, orthogonal exposure, linear composition and HC3.
Closed form by sign group supplies oracle; the detector receives individual leverage and
residual polynomials; a third implementation refits the two-fraction model by QR.
"""
from verify import arb,arb_poly,isolate,np,pd,OUT,save
from truth import Q,product,evaluate,grid,GRIDS
import itertools,math
def ball(x):
    x=Q(x)
    return arb(x.numerator)/x.denominator
def critical(k,m):
    # Two-sided t with 8 - 3 df, integrating cos^4. Enclose the squared critical point.
    target=arb(k)/(20*m)
    l,r=Q(0),Q(30)
    for _ in range(75):
        t=(l+r)/2
        a=(ball(t)/arb(5).sqrt()).atan()
        s,c=a.sin(),a.cos()
        area=(s*c**3+3*(a+s*c)/2)/4
        tail=1-area/(arb.pi()*3/16)
        if tail>target:l=t
        elif tail<target:r=t
        else:raise ArithmeticError('indeterminate t quantile')
    return l*l,r*r
def diff(b,a,threshold):
    # Sign of squared t minus threshold. Polynomial in v=(t-c)^2.
    num=product([25,46,25],[25,46,25])
    e=product([1,2,1],[25,54,25])
    f=product([0,1,1],[25,14,25])
    return [b*b*x-8*threshold*(y+a*a*z) for x,y,z in zip(num,e,f)]
def oracle(C,k,bs,amps,center):
    # Two fixed rejections; no candidates can pass rank k-1; all remaining genes fail rank m.
    for j,b in enumerate(bs):
        a=amps[j]
        if j<2:assert min(diff(b,a,C[0][1]))>0
        elif j>=k:assert max(diff(b,a,C[-1][0]))<0
        else:assert max(diff(b,a,C[k-2][0]))<0
    radii=[]
    for crit in C[k-1]:
        coeff=diff(bs[k-1],amps[k-1],crit)
        # Strictly decreasing on v>=0, opposite endpoint signs.
        assert coeff[0]>0 and max(coeff[1:])<0
        l=Q(0);r=min(center,1-center)
        assert evaluate(coeff,r*r)<0
        for _ in range(60):
            x=(l+r)/2
            if evaluate(coeff,x*x)>0:l=x
            else:r=x
        radii.extend((l,r))
    lo,hi=min(radii),max(radii)
    for j in range(2,k-1):
        coeff=diff(bs[j],amps[j],C[k-1][1])
        assert coeff[0]+sum(min(0,z)*hi**(2*i) for i,z in enumerate(coeff[1:],1))>0
    assert hi-lo<Q(1,10**14)
    return [(center-hi,center-lo),(center+lo,center+hi)]
W=list(itertools.product((-1,1),repeat=3))
def responses(bs,amps):
    return [[b*x+a*z+x*z for b,a in zip(bs,amps)] for x,z,w in W]
def models(Y,c):
    # H_ij = P_ij / D. Residual/(1-h) = ((DI-P)Y)_i / (D-P_ii).
    d=arb_poly([ball(Q(1,2)-c),arb(1)/2])
    D=8*(d*d+1)
    col=[z+w*d for x,z,w in W]
    H=[[(1+x*xx)*(1+d*d)+col[i]*col[j] for j,(xx,_,_) in enumerate(W)]
                 for i,(x,_,_) in enumerate(W)]
    R=[D-H[i][i] for i in range(8)]
    # Diagonal denominators have only two distinct forms (z*w = +/- 1).
    signs=[z*w for x,z,w in W]
    reps={k:signs.index(k) for k in [-1,1]}
    for i,r in enumerate(R):
        assert r.degree()==2 and all((r[j]-R[reps[signs[i]]][j]).contains(0) for j in range(3))
        assert r[0]>abs(r[1]) and r[2]>0
    common=(R[reps[-1]]*R[reps[1]])**2
    models=[]
    for y0 in zip(*Y):
        y=[ball(x) for x in y0]
        b=sum(x*r for (x,_,_),r in zip(W,y))/8
        v=arb_poly([])
        for i in range(8):
            num=D*y[i]-sum(H[i][j]*y[j] for j in range(8))
            v+=(num*R[reps[-signs[i]]])**2
        models.append((common*(64*b*b),v))
    return models
def fit(t,Y,c):
    x,z,w=np.array(W).T
    f=.5+.25*(z+(float(t)-float(c))*w)
    assert np.all((f>0)&(f<1))
    X=np.column_stack((np.ones(8),x,f))
    Qd,R=np.linalg.qr(X);B=np.linalg.solve(R,Qd.T);coef=B@Y
    se=np.linalg.norm((Y-X@coef)*(B[1]/(1-np.sum(Qd**2,axis=1)))[:,None],axis=0)
    z=np.arctan(abs(coef[1]/se)/math.sqrt(5))
    return 1-(12*z+8*np.sin(2*z)+np.sin(4*z))/(6*math.pi)
def calls(p):
    ix=np.argsort(p);rank=np.flatnonzero(p[ix]<=.05*np.arange(1,len(p)+1)/len(p))
    return set(ix[:rank[-1]+1]) if len(rank) else set()
def run():
    m=10
    C=[critical(k,m) for k in range(1,m+1)]
    crit=[ball(x).union(ball(y)) for x,y in C]
    rows=[];grids=[]
    for k,(c,amp,delta) in itertools.product([3,6,9],[(Q(347,1000),2,.006),(Q(541,1000),7,.0007),
                          (Q(623,1000),16,.00003),(Q(253,1000),24,.000002)]):
        scale=math.sqrt(float(C[k-1][0])*8/25)
        beta=Q(round(scale*(1+delta)*10**10),10**10)
        other=Q(round((scale+math.sqrt(float(C[k-2][0])*8/25))*5*10**9),10**10)
        bs=[Q(100)]*2+[other]*(k-3)+[beta]+[Q(1,100)]*(m-k)
        A=[0]*m;A[k-1]=amp
        truth=oracle(C,k,bs,A,c)
        Y=responses(bs,A);obs=np.asarray(Y,dtype=float)
        pairs=models(Y,c)
        ev,gaps,nodes=isolate(pairs,0,np.arange(m),crit,1,0,tol=4e-9)
        assert len(ev)==2 and not gaps,(k,c,ev,gaps[:3])
        for j,(e,(ll,rr)) in enumerate(zip(ev,truth)):
            assert e['left']<=ll<=rr<=e['right']
            assert e['trigger']==k-1 and e['genes']==list(range(2,k))
            assert [e['old'],e['new']]==([2,k] if j==0 else [k,2])
            p0=fit(e['left'],obs,c);p1=fit(e['right'],obs,c)
            assert calls(p0)==set(range(e['old'])) and calls(p1)==set(range(e['new']))
            for i in range(m):
                v=p0.copy();v[i]=p1[i]
                r=p1.copy();r[i]=p0[i]
                assert calls(v)==calls(p1 if i==k-1 else p0)
                assert calls(r)==calls(p0 if i==k-1 else p1)
            rows.append(dict(rank=k,center=float(c),amplitude=amp,beta=float(beta),multiplier=delta,
                         t_lower_exact=str(ll),t_upper_exact=str(rr),left=e['left'],right=e['right'],n_changed=k-2,
                         trigger_zero_based=e['trigger'],nodes=nodes))
        def state(t):
            assert all(not (l<=t<=r) for l,r in truth)
            s=calls(fit(t,obs,c))
            assert s==set(range(k if truth[0][1]<t<truth[1][0] else 2))
            return s
        for n in GRIDS:
            g=grid(state,n)
            grids.append(dict(n=n,rank=k,amplitude=amp,missed=2*(k-2)-g['observed_transitions'],**g))
    df=pd.DataFrame(rows);gf=pd.DataFrame(grids)
    df.to_csv(OUT/'truth_hc3_oracle.csv',index=False);gf.to_csv(OUT/'truth_hc3_grids.csv',index=False)
    result=dict(families=len(df)//2,located=len(df),transitions=int(df.n_changed.sum()),max_width=float(max(df.right-df.left)),
                grid_missed=gf.groupby('n').missed.sum().to_dict(),errors=0,unresolved=0)
    print(result,flush=True);save('truth_hc3',result)
if __name__=='__main__':run()
