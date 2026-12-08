"""An interval is stable only if its BH decisions are forced by |t| bounds."""
from core import EPS, np, step, observed_grid

class NeedSplit(Exception):
    pass

class JointDesign:
    def __init__(self,model):
        self.model=model
        U=np.linalg.qr(np.c_[model.D,model.E[:,model.nc:]],mode="reduced")[0]
        self.U=U
        self.UY=U.T@model.Y
        T=U.T@model.D; V=U.T@model.E
        assert max(np.linalg.norm(U@T-model.D),np.linalg.norm(U@V-model.E))<1e-11
        self.u=np.vstack([np.zeros(U.shape[1]),U])
        outer=self.u[:,:,None]*self.u[:,None,:]
        sq=np.sqrt(1.-(self.u**2).sum(1))
        assert sq.min()>1e-5
        ident=np.eye(U.shape[1])
        S=ident-outer/(1.+sq)[:,None,None]
        self.Sinv=ident+outer/(sq*(1.+sq))[:,None,None]
        self.T=S@T;self.V=S@V
        assert np.max(abs(S@self.Sinv-ident))<2e-13

    def operator(self,c,h):
        Q,R=np.linalg.qr(self.T+c*self.V,mode="reduced")
        cond=np.linalg.cond(R)
        if np.any(~np.isfinite(cond)) or cond.max()>1e9:raise NeedSplit("rank")
        ri=np.linalg.inv(R); ell=ri[:,1:2,:]; G=self.V@ri
        opnorm=lambda v:np.linalg.norm(v,ord=2,axis=(-2,-1))
        rho=h*opnorm(G)
        if rho.max()>=1-1e-10:raise NeedSplit("radius")
        qt=Q.transpose(0,2,1);gt=G.transpose(0,2,1)
        A=qt@G;H=A+A.transpose(0,2,1);J=gt@G
        b0=qt;b1=gt-H@b0;b2=-H@b1-J@b0;b3=-H@b2-J@b1
        ellnorm=np.linalg.norm(ell[:,0,:],axis=1)
        tail=ellnorm*h**4*(opnorm(H@b3+J@b2)+h*opnorm(J@b3))/(1-rho)**2
        tail+=1024*EPS*(1+cond)*(1+ellnorm)
        # Project the full/delete-one rows back to the common joint subspace.
        rows=np.stack([((ell@b)@self.Sinv)[:,0,:] for b in (b0,b1,b2,b3)])
        adjustment=np.sum(rows*self.u[None,:,:],axis=2)
        return rows,adjustment,tail,float(rho.max()),float(cond.max())

    def bounds(self,op,ix,h):
        rows,adj,tail,_,_=op
        k=len(ix); low=np.zeros(k); high=np.zeros(k)
        for start in range(0,k,384):
            sl=slice(start,min(k,start+384)); j=ix[sl]
            uy=np.ascontiguousarray(self.UY[:,j]); y=np.ascontiguousarray(self.model.Y[:,j])
            v=(rows.reshape(-1,rows.shape[-1])@uy).reshape(4,rows.shape[1],-1)
            v[:,1:,:]-=adj[:,1:,None]*y[None,:,:]
            a=v[:,0,:]; d=a[:,None,:]-v[:,1:,:]; yn=self.model.yn[j]
            eb=h*h*abs(a[2])+h**3*abs(a[3])+tail[0]*yn
            bmin=np.maximum(0,abs(a[0])-h*abs(a[1])-eb)
            bmax=abs(a[0])+h*abs(a[1])+eb
            de=h*h*abs(d[2])+h**3*abs(d[3])+(tail[0]+tail[1:,None])*yn
            err=np.linalg.norm(de,axis=0)
            vel=(d[1]**2).sum(0);dot=(d[0]*d[1]).sum(0)
            t=np.clip(np.divide(-dot,vel,out=np.zeros_like(vel),where=vel>0),-h,h)
            semin=np.maximum(0,np.linalg.norm(d[0]+t*d[1],axis=0)-err)
            semax=np.maximum(np.linalg.norm(d[0]+h*d[1],axis=0),np.linalg.norm(d[0]-h*d[1],axis=0))+err
            good=semin>EPS
            l=np.divide(bmin,semax,out=np.zeros_like(bmin),where=good)
            u=np.divide(bmax,semin,out=np.full_like(bmax,np.inf),where=good)
            low[sl]=np.maximum(0,l-1e-10*(1+l))
            high[sl]=(1+1e-10)*u+1e-10
        return low,high

def certificate(model):
    tr=observed_grid(model,101)
    joint=JointDesign(model)
    m=len(model.genes);base=tr.baseline
    always=np.ones(m,bool);ever=np.zeros(m,bool)
    leaves=[];operators=0;split_failures=0;maxrho=0.;maxcond=0.
    def take(a,b,must,poss,lo,hi):
        always[:] &= must
        ever[:] |= poss
        leaves.append((a,b,np.packbits(must,bitorder="little"),np.packbits(poss,bitorder="little"),lo[model.probes],hi[model.probes]))
    def visit(a,b,depth,ix,lo,hi):
        nonlocal operators,split_failures,maxrho,maxcond
        mid=(a+b)/2;h=(b-a)/2
        try:
            op=joint.operator(mid,h);operators+=1
            maxrho=max(maxrho,op[-2]);maxcond=max(maxcond,op[-1])
            L,H=joint.bounds(op,ix,h)
            lo=lo.copy();hi=hi.copy()
            lo[ix]=np.maximum(lo[ix],L);hi[ix]=np.minimum(hi[ix],H)
            assert np.all(lo<=hi)
        except NeedSplit:
            split_failures+=1
            if depth<10:
                visit(a,mid,depth+1,ix,lo,hi);visit(mid,b,depth+1,ix,lo,hi)
                return
        must=step(lo,model.crit+model.pad);poss=step(hi,model.crit-model.pad)
        assert np.all(~must|poss)
        candidate=np.where(base,~must,poss)&~tr.flips()
        if candidate.any():
            tr.fit(mid) # Always a full, actually fitted model; never a fabricated p-vector.
            candidate &= ~tr.flips()
            assert not np.any(candidate&~(poss&~must))
        if candidate.any() and depth<10:
            active=np.flatnonzero(poss&~must)
            visit(a,mid,depth+1,active,lo,hi);visit(mid,b,depth+1,active,lo,hi)
        else:
            take(a,b,must,poss,lo,hi)
    ix=np.arange(m);lo=np.zeros(m);hi=np.full(m,np.inf)
    for i in range(16):visit(i/16,(i+1)/16,4,ix,lo,hi)
    assert leaves[0][0]==0 and leaves[-1][1]==1
    assert all(x[1]==y[0] for x,y in zip(leaves,leaves[1:]))
    assert not np.any(always&np.isfinite(tr.no)) and not np.any(~ever&np.isfinite(tr.yes))
    diag=dict(leaves=len(leaves),operators=operators,actual_fits=len(tr.times),max_rho=maxrho,max_condition=maxcond,failed_nodes=split_failures)
    return tr,always,~ever,leaves,diag
