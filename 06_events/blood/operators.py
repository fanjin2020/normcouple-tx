"""Ball Taylor coefficients of full fixed-response HC3 operators; variable u=(t-c)/h."""
from inputs import *
from flint import arb, arb_mat, arb_series, ctx
import time
ctx.prec=100
ONE=arb(1)
UNIT=arb(0,1)
def series(items,n):
    return arb_series(list(items),n)
def midrad(m):
    seq=m.entries()
    return np.array([float(a.mid()) for a in seq]).reshape(m.nrows(),-1),np.array([float(a.rad()) for a in seq]).reshape(m.nrows(),-1)
def matrix(a):
    return arb_mat(np.asarray(a,dtype=float).tolist())
def mv_enclose(vals,base,n):
    # Taylor coefficients f^(i)(s)/i! at every s in [-1,1] by the mean value theorem.
    vals=list(vals)
    for i in range(n-2,-1,-1):
        vals[i]=vals[i].intersection(base[i]+UNIT*(i+1)*vals[i+1])
    return vals
def fraction_series(d,c,h,n,center=None):
    w=arb(0) if center is None else UNIT
    if d.kind=='linear':
        return [[series([arb(float(x))+(arb(float(y))-float(x))*(c+w*h),
                       (arb(float(y))-float(x))*h],n) for x,y in zip(v,u)]
                        for v,u in zip(d.fa,d.fb)],None
    u=series([c+w*h,h],n)
    def meanlog(row,ex):
        return sum(((ex*float(v)+1).log() for v in row if v>0),series([0],n))/25
    offset=[meanlog(d.C[j],(u*float(d.V[j])).exp())/float(d.gamma)-u*float(d.V[j]) for j in range(6)]
    logits=[];fractions=[]
    for i in range(59):
        ex=(u*float(d.U[i])).exp()
        v=[]
        for j in range(6):
            f=meanlog(d.A[i,j],ex)/float(d.gamma)-offset[j]
            if center is not None:
                f=series(mv_enclose([f[k] for k in range(n)],center[0][i][j],n),n)
            v.append(f)
        logits.append(v)
        exps=[f.exp() for f in v]
        inv=1/sum(exps)
        fs=[f*inv for f in exps]
        if center is not None:
            fs=[series(mv_enclose([f[k] for k in range(n)],center[1][i][j],n),n) for j,f in enumerate(fs)]
        fractions.append(fs)
    return fractions,(logits,fractions)
def mult(a,b,n):
    return [sum((a[i]*b[k-i] for i in range(1,k+1)),a[0]*b[k]) for k in range(n)]
def trans(a):
    return [b.transpose() for b in a]
def solve(d,c,h,n,pre,center=None):
    fs,trace=fraction_series(d,c,h,n,None if center is None else center[0])
    cols=[]
    for k in range(n):
        V=arb_mat([([float(v) for v in row] if k==0 else [0]*5)+[f[k] for f in frac[1:]] for row,frac in zip(d.X,fs)])
        cols.append(V*pre)
    if center is not None:
        cols=mv_mat(cols,center[1])
    G=mult(trans(cols),cols,n)
    if center is not None:
        G=mv_mat(G,center[2])
    inv=[G[0].inv()]
    for k in range(1,n):
        s=sum((G[j]*inv[k-j] for j in range(2,k+1)),G[1]*inv[k-1])
        inv.append(-inv[0]*s)
    if center is not None:
        inv=mv_mat(inv,center[3])
    q=mult(inv,trans(cols),n)
    if center is not None:
        q=mv_mat(q,center[4])
    e=arb_mat([[pre[1,j] for j in range(10)]])
    w=[e*y for y in q]
    P=mult(cols,q,n)
    if center is not None:
        w=mv_mat(w,center[5])
        P=mv_mat(P,center[6])
    # HC3 = Euclidean norm of diag(w/(1-leverage))*(I-H)*Y.
    v=[]
    for i in range(59):
        b=series([a[0,i] for a in w],n)
        dv=1-series([a[i,i] for a in P],n)
        if not dv[0]>0:raise ArithmeticError('leverage')
        v.append(b/dv)
    W=[]
    for k in range(n):
        rows=[[w[k][0,i] for i in range(59)]]
        for i in range(59):
            vi=[v[i][j] for j in range(k+1)]
            rows.append([int(i==j)*vi[-1]-sum(vi[a]*P[k-a][i,j] for a in range(k+1)) for j in range(59)])
        W.append(arb_mat(rows))
    return W,(trace,cols,G,inv,q,w,P)
def mv_mat(mats,base):
    vals=list(mats)
    for k in range(len(vals)-2,-1,-1):
        b=base[k]+vals[k+1]*(UNIT*(k+1))
        vals[k]=arb_mat(b.nrows(),b.ncols(),[x.intersection(y) for x,y in zip(vals[k].entries(),b.entries())])
    return vals
def build(d,l,r,n):
    ctx.cap=n
    c=(r+l)/2;h=(r-l)/2
    pre=matrix(np.linalg.inv(np.linalg.qr(d.design(c))[1]))
    pts,trace=solve(d,arb(c),arb(h),n,pre)
    ranges,_=solve(d,arb(c),arb(h),n,pre,trace)
    cen=np.array([midrad(a) for a in pts]); balls=np.array([midrad(a) for a in ranges])
    assert np.isfinite(cen).all() and np.isfinite(balls).all()
    return cen,balls
def checkcrit(d):
    # Outward verification of the two-sided t_49 tail at both ends of the bracket.
    def tail(x):
        a=(x/7).atan()
        sn,cs=a.sin(),a.cos()
        v,total=a,arb.pi()/2
        fac=sn*cs
        for i in range(2,49,2):
            v=(fac+(i-1)*v)/i
            total=total*(i-1)/i
            fac*=cs*cs
        return 1-v/total
    for i,z in enumerate(d.crit):
        p=arb(i+1)/(20*len(d.crit))
        assert tail(arb(float(z))-arb('1e-11'))>p and tail(arb(float(z))+arb('1e-11'))<p,i
    print('Arb brackets validated:',len(d.crit),flush=True)
if __name__=='__main__':
    d=Data()
    n=8
    for a,b in [(0,1/16),(.5,.5+1/32),(.9375,1),(0,1/32),(0,1/64)]:
        tm=time.perf_counter()
        try:
            c,z=build(d,a,b,n)
            print(a,b,'time',time.perf_counter()-tm,'center',np.max(abs(c[:,0]),axis=(1,2)),'uniform',np.max(abs(z[:,0])+z[:,1],axis=(1,2)),flush=True)
            w=c[0,0]@d.Y
            beta,se=d.fit((a+b)/2)
            print('diff',require(w[0],beta),require(np.linalg.norm(w[1:],axis=0),se),flush=True)
        except (ZeroDivisionError,ArithmeticError,ValueError) as err:print(a,b,str(err)[:120],flush=True)
    checkcrit(d)
