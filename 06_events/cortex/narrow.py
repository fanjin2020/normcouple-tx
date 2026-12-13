"""Second conservative screen for near-threshold genes. Never change the BH denominator."""
from jets import *
def split(X,n):
    a=np.array([midrad(x) for x in X])
    p=a[:n,0];u=abs(p)
    e=abs(a[n:,0]).sum(0)+a[:,1].sum(0)+u.sum(0)*2e-13+1e-36
    return p,e*1.000000001
def row_prod(U,Z,matrix_product):
    # majorize the whole discarded tail, not just its first coefficient
    X,r=U;Y,s=Z;n=len(X)
    op=np.matmul if matrix_product else np.multiply
    nominal=np.stack([sum(op(X[j],Y[k-j]) for j in range(k+1)) for k in range(n)])
    ax=abs(X);ay=abs(Y)
    tail=op(r,ay.sum(axis=0)+s)+op(ax.sum(axis=0),s)
    rest=np.zeros_like(Y[0])
    for i in range(1,n):
        rest+=ay[n-i]
        tail+=op(ax[i],rest)
    mag=op(ax.sum(axis=0)+r,ay.sum(axis=0)+s)
    return nominal,(tail+2e-13*mag+1e-35)*1.000000001
def scores(vals,Y):
    z,q,w,v=vals
    def times_y(op):
        A,b=op
        return A@Y,(b+abs(A).sum(0)*2e-13)@abs(Y)*1.000000001+1e-30
    B,U=times_y(w)
    f,d=row_prod(z,times_y(q),True)
    d+=1e-14*(abs(f[0])+abs(Y))
    f[0]-=Y
    rv=row_prod(v,(f,d),False)
    b,b_err=row_prod((B,U),(B,U),False)
    a,a_err=row_prod(rv,rv,False)
    mag=abs(a).sum((0,1))
    return b[:,0],a.sum(1),b_err[0]*1.000000001,(a_err.sum(0)+mag*2e-13)*1.000000001
def tight(ops,Y,deg=6):
    z,q,w,v=[split(a,deg) for a in ops]
    v=(v[0].transpose(0,2,1),v[1].T)
    p=[]
    for j in range(0,Y.shape[1],192):
        p.append(scores((z,q,w,v),Y[:,j:j+192]))
    return tuple(np.concatenate(col,axis=-1) for col in zip(*p))
def narrow(ops,d,k,ids,c,h,ns=32):
    if not len(ids):return k,ids
    a,b,r,s=tight(ops,d.Y[:,ids])
    crit=d.crit[k:k+len(ids)]
    need=np.ones(len(ids),bool);maybe=np.zeros_like(need)
    for j in range(ns):
        l=-1+2*j/ns;u=-1+2*(j+1)/ns;am=(l+u)/2
        t=am**np.arange(len(a))
        powers=np.arange(len(a))
        tdel=powers*max(abs(l),abs(u))**np.maximum(powers-1,0)/ns
        ba=t@a;bb=t@b
        dr=(r+tdel@abs(a))*1.000000001+1e-13*abs(a).sum(0)
        ds=(s+tdel@abs(b))*1.000000001+1e-13*abs(b).sum(0)
        low=np.sqrt(np.maximum(0,ba-dr)/(bb+ds))-1e-11
        high=np.sqrt((ba+dr)/np.maximum(1e-300,bb-ds))+1e-11
        assert np.isfinite(low).all() and np.isfinite(high).all()
        sure=bh_score(low,crit+1e-11);may=bh_score(high,crit-1e-11)
        assert np.all(~sure|may)
        need&=sure;maybe|=may
    return k+int(need.sum()),ids[maybe&~need]
if __name__=='__main__':
    d=Data(sys.argv[1]);i,n,order=map(int,sys.argv[2:])
    start=time.perf_counter()
    x=box(d,i/n,(i+1)/n,order);t=time.perf_counter()
    k,ix,l,h=screen(x,d);t2=time.perf_counter()
    z,active=narrow(x,d,k,ix,(i+.5)/n,.5/n)
    print('box, screen, narrow',t-start,t2-t,time.perf_counter()-t2,k,len(ix),z,len(active),flush=True)
    if len(active):
        t=time.perf_counter();a=pairs(x,d.Y[:,active]);p=time.perf_counter();print('pairs',p-t,flush=True)
        e,g,nodes=isolate(a,z,active,critical(d),n,i,4e-9,max_nodes=4000)
        print(len(e),len(g),nodes,time.perf_counter()-p,flush=True)
