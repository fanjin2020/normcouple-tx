"""Directly refit the full family on both sides of all brackets, independent of Taylor inference."""
from base import *
class Point:
    def __init__(self,kind):
        d=Data(kind)
        self.kind=kind;self.Y=np.fromfile(PREP/'y.bin','<f8').reshape(N,M)
        self.genes=d.genes;self.index=d.index
        self.F=d.A;self.H=d.B
        # Different reference cell, column order, age scaling and no centering of expression.
        self.C=np.column_stack((d.X[:,0],[float(z['age'])/100 for z in d.samples],d.X[:,3],d.X[:,1]))
        self.cutoff=np.fromfile(TMP/'r_check.bin','<f8')[N:]**2
        self.buf=np.empty_like(self.Y)
    def score(self,t):
        f=self.F+t*(self.H-self.F)
        if self.kind=='logratio':
            f=np.power(self.F,1-t)*np.power(self.H,t)
            f/=f.sum(1,keepdims=True)
        X=np.column_stack((self.C,f[:,1:]))
        u,s,V=np.linalg.svd(X,full_matrices=False)
        assert s[0]/s[-1]<1e6
        a=(V[:,3]/s)@u.T
        e=1-np.einsum('ij,ij->i',u,u)
        assert min(e)>0
        np.matmul(u,u.T@self.Y,out=self.buf)
        self.buf-=self.Y
        self.buf*=self.buf
        v=((a/e)**2)@self.buf
        assert np.all(v>0)
        return (a@self.Y)**2/v
    def select(self,z):
        si=np.argsort(-z)
        v=np.where(z[si]>=self.cutoff)[0]
        return z>=self.cutoff[v[-1]] if len(v) else np.zeros(M,dtype=bool)
def check_event_fits(kind,src):
    d=Point(kind)
    p0=d.score(0);p1=d.score(1)
    a=d.select(p0);b=d.select(p1)
    lookup={z['gene']:int(int(z['minimum_peers'])>0) for z in read(ARC/'peer_witnesses.csv')}
    for j in np.flatnonzero(a!=b):
        x=p0.copy();x[j]=p1[j]
        assert (d.select(x)[j]!=b[j])==lookup[d.genes[j]]
    assert len(lookup)==sum(a!=b)==817
    start=time.perf_counter()
    events=src['events'];rows=[]
    for eid,r in enumerate(events,1):
        l=d.score(r['left']);h=d.score(r['right'])
        before=d.select(l);after=d.select(h)
        assert np.array_equal(before,a) and before.sum()==r['old'] and after.sum()==r['new'],(kind,eid,'sets')
        assert np.flatnonzero(before!=after).tolist()==r['genes']
        cut=d.cutoff[max(r['old'],r['new'])-1]
        assert np.flatnonzero((l>=cut)!=(h>=cut)).tolist()==[r['trigger']]
        for j in r['genes']:
            x=l.copy();y=h.copy()
            x[j]=h[j];y[j]=l[j]
            assert np.array_equal(d.select(x),after if j==r['trigger'] else before)
            assert np.array_equal(d.select(y),before if j==r['trigger'] else after)
        i=r['trigger'];g=d.genes[i]
        rows.append(dict(event=eid,trigger=g,old=int(before.sum()),new=int(after.sum()),
                  members=len(r['genes']),left_score_minus_critical=l[i]-cut,right_score_minus_critical=h[i]-cut))
        a=after
        if eid%100==0:print(kind,eid,'of',len(events),'sec',round(time.perf_counter()-start,1),flush=True)
    assert np.array_equal(a,b)
    write(OUT/(kind+'_svd.csv'),rows)
    print(kind,'validated',len(rows),'elapsed',time.perf_counter()-start,flush=True)
def testcrit():
    from flint import arb,ctx
    ctx.prec=100
    def tail(t):
        s=t/(DF+t*t).sqrt();z=1-s*s
        F=s;v=s
        for j in range(3,278,2):
            F*=z
            v=(F+(j-1)*v)/j
        return 1-v/total
    total=arb(1)
    for j in range(3,278,2):total=total*(j-1)/j
    for j,v in enumerate(np.fromfile(PREP/'critical_t.bin','<f8')):
        p=arb(j+1)/(20*M)
        assert tail(arb(float(v))-arb('1e-11'))>p and tail(arb(float(v))+arb('1e-11'))<p
    assert j==M-1
    save('critical_test',dict(df=DF,passed=j+1,halfwidth=1e-11))
    print('t critical values passed',j+1,flush=True)
if __name__=='__main__':
    dirs()
    if len(sys.argv)==1:testcrit()
    for kind in sys.argv[1:] or KINDS:
        search=get(kind+'_search')
        assert not search['gaps']
        check_event_fits(kind,search)
