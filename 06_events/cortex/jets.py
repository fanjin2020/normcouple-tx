"""Compact HC3 Taylor enclosures using a fixed change of basis on each block."""
from base import *
from operators import arb,arb_mat,arb_series,ctx,series,matrix,midrad,mult,mv_mat,trans,mv_enclose,UNIT
from flint import arb_poly
from verify import isolate
from events import Search
ctx.prec=105
def get_X(d,c,h,n,main=None):
    x=arb(0) if main is None else UNIT
    F=[]
    for i,(a,b) in enumerate(zip(d.A,d.B)):
        X=series([c+x*h,h],n)
        if d.kind=='linear':
            row=[X*(arb(float(v))-float(u))+float(u) for u,v in zip(a[:-1],b[:-1])]
        else:
            aw=[arb(float(u)) for u in a]
            rate=[(arb(float(v))/u).log() for v,u in zip(b,aw)]
            shift=(min(float(r.mid()) for r in rate)+max(float(r.mid()) for r in rate))/2
            exp=[(X*(r-shift)).exp()*u for u,r in zip(aw,rate)]
            inv=1/sum(exp)
            row=[u*inv for u in exp[:-1]]
        F.append(row)
    return [arb_mat([([float(x) for x in d.X[i]] if j==0 else [0]*4)+[v[j] for v in F[i]] for i in range(N)]) for j in range(n)]
def factors(d,c,h,n,T,central=None):
    A=get_X(d,c,h,n,central)
    if central is not None:A=mv_mat(A,central[0])
    Z=[v*T for v in A]
    G=mult(trans(Z),Z,n)
    if central is not None:G=mv_mat(G,central[1])
    K=[G[0].inv()]
    for k in range(1,n):
        s=sum((G[j]*K[k-j] for j in range(2,k+1)),G[1]*K[k-1])
        K.append(-K[0]*s)
    if central is not None:
        for _ in range(4):
            K=mv_mat(K,central[2])
            for k in range(1,n):
                s=sum((G[j]*K[k-j] for j in range(2,k+1)),G[1]*K[k-1])
                bound=-K[0]*s
                K[k]=arb_mat(D,D,[x.intersection(y) for x,y in zip(K[k].entries(),bound.entries())])
    Q=mult(K,trans(Z),n)
    if central is not None:Q=mv_mat(Q,central[3])
    e=arb_mat([[T[1,j] for j in range(D)]])
    w=[e*v for v in Q]
    # Leverages without forming a full n x n projection.
    zz=[u.tolist() for u in Z];qq=[u.transpose().tolist() for u in Q]
    diag=[]
    for i in range(N):
        vs=[sum(a*b for j in range(k+1) for a,b in zip(zz[j][i],qq[k-j][i])) for k in range(n)]
        if central is not None:vs=mv_enclose(vs,central[4][i],n)
        diag.append(vs)
    vv=[]
    for i,vs in enumerate(diag):
        assert 1-vs[0]>0
        v=series([a[0,i] for a in w],n)/(1-series(vs,n))
        vv.append(v)
    V=[arb_mat([[a[j] for a in vv]]) for j in range(n)]
    return (Z,Q,w,V),(A,G,K,Q,diag)
def upper(a):
    x,y=midrad(a)
    return (abs(x)+y)*(1+1e-12)+1e-40
def ball_tail(a):
    assert np.all(np.isfinite(a)) and np.min(a)>=0
    return arb_mat(*a.shape,[arb(0,float(x)) for x in a.ravel()])
def addtail(x,r):return x+[ball_tail(r)]
def inverse_tail(g0,g,forcing,r):
    # For R = true - polynomial, bound R = defect + T R and R' = defect' + T'R + T R'.
    # g0 bounds the inverse constant term; higher terms in g are nonnegative majorants.
    inflate=1.000000001
    times=(lambda x:g0@x) if g0.shape[0]==D else (lambda x:g0*x)
    norm=(lambda x:x.sum(axis=1).max()) if g0.shape[0]==D else (lambda x:x.max())
    rho=inflate*norm(times(sum(g[1:])))
    if rho>=.96:raise ArithmeticError('contraction: '+str(rho))
    drho=inflate*norm(times(sum(k*x for k,x in enumerate(g[1:],1))))
    v0=inflate*times(sum(forcing))
    v1=inflate*times(sum((1+k/r)*x for k,x in enumerate(forcing)))
    bound=v0.max()/(1-rho)
    derivative=(v1.max()+drho*bound/r)/(1-rho)
    return np.full_like(v0,inflate*max(derivative,bound)+1e-36)
def box(d,left,right,n=14):
    ctx.cap=n
    c=(left+right)/2;h=(right-left)/2
    T=matrix(np.linalg.inv(np.linalg.qr(d.design(c))[1]))
    r=n-1
    (Z,Q,w,V),(_,G,K,_,diags)=factors(d,arb(c),arb(h),r,T)
    # Centre coefficients are ball-valued. Only the design needs a uniform derivative.
    top=upper(get_X(d,arb(c),arb(h),n,True)[r]*T)
    z=list(map(upper,Z))+[top];q=list(map(upper,Q))
    g=list(map(upper,G))
    for k in range(r,2*r+1):g.append(sum(z[i].T@z[k-i] for i in range(k-r,r+1)))
    forcing=[sum(g[k-i]@q[i] for i in range(max(0,k-2*r),r)) for k in range(r,3*r)]
    forcing[0]+=top.T
    qr=inverse_tail(upper(K[0]),g,forcing,r)
    wr=upper(T)[1:2]@qr*1.000000001
    q.append(qr)
    diag=np.array([[float(abs(x).upper()) for x in row] for row in diags]).T*1.000000001
    b=[x[None,:] for x in diag]
    for k in range(r,2*r+1):
        b.append(sum((z[i]*q[k-i].T).sum(axis=1)[None,:] for i in range(k-r,r+1)))
    assert np.max(sum(b))<1
    v=list(map(upper,V))
    f=[sum(b[k-i]*v[i] for i in range(max(0,k-2*r),r)) for k in range(r,3*r)]
    f[0]+=wr
    vr=inverse_tail(1/(1-b[0]),b,f,r)
    return addtail(Z,top),addtail(Q,qr),addtail(w,wr),addtail(V,vr)
def pack(x):
    a=np.array([midrad(v) for v in x])
    assert np.isfinite(a).all()
    p=a[:,0];r=a[:,1]
    return p[0],p[1],((abs(p[2:]).sum(axis=0)+r.sum(axis=0))*(1+5e-14)+abs(p[:2]).sum(axis=0)*1e-15+1e-40)
def dot(U,Y):
    a,b,r=U
    if isinstance(Y,np.ndarray):
        ay=abs(Y)
        return a@Y,b@Y,(r+3e-13*(abs(a)+abs(b)+r))@ay
    x,y,t=Y
    R=(abs(a)+abs(b))@t+abs(b)@abs(y)+r@(abs(x)+abs(y)+t)
    R+=3e-13*((abs(a)+abs(b)+r)@(abs(x)+abs(y)+t))
    return a@x,a@y+b@x,R
def grid_score(ops,Y):
    """Uniform bounds on the score using a first-order centre and a remainder.
    Guarded BLAS operations; not an assumption of exact interval matrix products.
    """
    Z,Q,w,V=ops
    a,b,r=dot(w,Y)
    delta=(abs(b)+r)*1.00000000001+1e-24
    L=np.maximum(abs(a)-delta,0)
    U=abs(a)+delta
    X,dX,e=dot(Z,dot(Q,Y))
    R=Y-X
    H=(abs(dX)+e+3e-14*(abs(Y)+abs(X)))*1.00000000001+1e-24
    v,dv,rv=(h.T for h in V)
    vl=np.maximum(0,abs(v)-abs(dv)-rv)
    vh=abs(v)+abs(dv)+rv
    denlow=np.linalg.norm(vl*np.maximum(0,abs(R)-H),axis=0)
    denhi=np.linalg.norm(vh*(abs(R)+H),axis=0)
    assert np.min(denlow)>0
    return (L.ravel()/denhi)*(1-1e-11)-1e-13,(U.ravel()/denlow)*(1+1e-11)+1e-13
def screen(x,d):
    ops=tuple(pack(a) for a in x)
    out=[[],[]]
    for i in range(0,M,640):
        low,high=grid_score(ops,d.Y[:,i:i+640])
        out[0].append(low);out[1].append(high)
    lo,hi=[np.concatenate(a) for a in out]
    yes,may=bh_score(lo,d.crit+1e-11),bh_score(hi,d.crit-1e-11)
    assert np.all(~yes|may)
    return int(yes.sum()),np.flatnonzero(may&~yes),lo,hi
def pairs(ops,Y):
    Z,Q,w,V=ops
    y=matrix(Y);n=len(Q)
    beta=[(j*y).entries() for j in w]
    fitted=mult(Z,[q*y for q in Q],n)
    resid=[(y-fitted[0]).tolist()]+[(-f).tolist() for f in fitted[1:]]
    vv=[arb_poly([v[0,i] for v in V])**2 for i in range(N)]
    ans=[]
    for j in range(Y.shape[1]):
        f=arb_poly([v[j] for v in beta])**2
        den=sum((vv[i]*arb_poly([r[i][j] for r in resid])**2 for i in range(N)),arb_poly([]))
        ans.append((f,den))
    return ans
def critical(d):
    return [(arb(float(c))+arb(0,'1e-11'))**2 for c in d.crit]
def inspect(kind,i,n,order=14):
    d=Data(kind);C=critical(d);c=(i+.5)/n;h=.5/n
    tm=time.perf_counter();x=box(d,i/n,(i+1)/n,order)
    b=time.perf_counter()
    k,ids,lo,hi=screen(x,d);s=time.perf_counter()
    print(kind,i,n,'box',round(b-tm,3),'screen',round(s-b,3),k,len(ids),flush=True)
    for u in (-1,0,1):
        a=d.stat(c+h*u);assert np.all((a>=lo)&(a<=hi))
    if len(ids)>500:return
    a=pairs(x,d.Y[:,ids]);p=time.perf_counter()
    print('pairs',len(a),p-s,flush=True)
    ev,gaps,nodes=isolate(a,k,ids,C,n,i,4e-9,max_nodes=2500)
    print('events',len(ev),'gaps',len(gaps),'nodes',nodes,'time',time.perf_counter()-p,flush=True)
if __name__=='__main__':
    inspect(sys.argv[1],*map(int,sys.argv[2:]))
