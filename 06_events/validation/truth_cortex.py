"""Full-sized controls for search.tile. Truth is obtained without fitting a regression."""
from pathlib import Path
import os,sys,time,math,json,hashlib,tempfile
HERE=Path(__file__).resolve().parent
CORTEX=HERE.parent/'cortex'
sys.path.insert(0,str(CORTEX))
import search as engine
from base import Data,PREP,N,M,D,np
from fractions import Fraction as F
from math import comb
from numpy.polynomial import Polynomial as P
from decimal import Decimal,localcontext
H=12
GRID=[2,5,21,41,101,201]
def coord(t,kind):
    if kind=='linear':return 2*t-1
    s=(t-.5)*math.log(5/3)
    return math.sqrt(15)*math.sinh(s)/(.75+math.sqrt(15)/16*math.cosh(s))
def pos(d,kind):
    # Invert the fraction coordinate, independently of the solver's design evaluations.
    a,b=0.,1.
    for _ in range(55):
        c=(a+b)*.5
        if coord(c,kind)<d:a=c
        else:b=c
    return (a+b)/2
def se(d,A,G):
    q=1+d*d
    h=N//2
    r=(d*A-G)**2/q**2
    return math.sqrt(h/N**2*((1+d*d*r)/(1-(7+1/q)/h)**2+(1+r)/(1-(2+d*d/q)/h)**2))
def dy(x):
    return round(x*2**34)/2**34
def pattern(name,crit):
    # One narrow return, a wider return, single-flight, disjoint and double-trigger controls.
    z=-.126 if name!='wide' else .257
    half={'needle':.00009,'wide':.022,'solo':.006,'disjoint':-.005,'tie':.00009}[name]
    def driver(direction):
        A=1.5;G=dy(A*(z+direction*.031))
        edge=z-direction*half
        return (dy(crit[H-1]*se(edge,A,G)),A,G)
    team=[driver(1),driver(-1)]
    if name=='solo':team=team[:1]
    elif name=='tie':team=[team[0],team[0],team[1]]
    if name!='solo':
        team+=[(dy(crit[H-1]*se(z,0,0)*1.0015),0.,0.)]*3
    return [(1.,0.,0.)]*(H-len(team))+team+[(1/128,0.,0.)]*(M-H),H-len(team)
def sign(j):
    return np.array([(-1)**((k&j).bit_count()) for k in range(N//2)],float)
def fixture(name,kind):
    d=Data.__new__(Data)
    d.kind=kind;d.crit=np.fromfile(PREP/'critical_t.bin','<f8')
    assert len(d.crit)==M
    n=N//2
    one=np.ones(n);x,s,u=[np.tile(sign(i),2) for i in (1,2,3)]
    z=np.r_[sign(9),0*one];w=np.r_[0*one,sign(9)]
    U=np.array([np.r_[sign(i),0*one] for i in range(4,9)]).T
    d.X=np.column_stack([np.ones(N),x,np.r_[-one,one],s])
    Q=np.column_stack([d.X,U,z,w,u])
    assert np.all((Q.T@Q)==np.diag([N]*4+[n]*7+[N]))
    def make(side):
        f=np.column_stack([np.array([1/8]*4+[1/4])+U/128,1/8+(z+side*w)/32])
        f=np.column_stack([f,1-f.sum(1)])
        assert f.min()>0 and np.all(f.sum(1)==1)
        return f
    d.A=make(-1);d.B=make(1)
    pars,L=pattern(name,d.crit)
    ids=np.random.default_rng(2401).permutation(M)
    p=np.array(pars);Y=np.empty((N,M))
    Y[:,ids]=x[:,None]*p[:,0]+u[:,None]+z[:,None]*p[:,1]+w[:,None]*p[:,2]
    assert np.all(Y.mean(0)==0)
    d.Y=Y
    return d,pars,L,ids
def poly(param,crit):
    # Sign of B^2 - c^2 se^2 after clearing strictly positive denominators.
    B,A,G=map(F,param);c=F(crit);h=N//2
    t=P([F(0),F(1)]);q=t*t+1
    a=q*(h-7)-1;b=q*(h-2)-t*t
    e=(t*A-G)**2
    pol=(a*b)**2*(B*N)**2-((q*q+e*t*t)*b*b+(q*q+e)*a*a)*(c*c*h**3)
    assert all(type(x) is F for x in pol.coef)
    den=math.lcm(*(x.denominator for x in pol.coef))
    return [int(x*den) for x in pol.coef]
def roots(p):
    # Descartes via d=(s-1)/(s+1), followed by exact de Casteljau subdivision.
    n=len(p)-1
    a=[sum(p[j]*comb(j,i)*2**i*(-1)**(j-i) for j in range(i,n+1)) for i in range(n+1)]
    c=[sum(a[j]*comb(i,j)*(math.factorial(n)//comb(n,j)) for j in range(i+1)) for i in range(n+1)]
    out=[]
    def visit(v,l,r,level):
        assert v[0] and v[-1] and level<=62
        nonzero=[x>0 for x in v if x]
        change=sum(x!=y for x,y in zip(nonzero,nonzero[1:]))
        if not change:return
        if change==1 and level>=48:
            out.append(((l+r)/2,1 if v[0]<0 else -1));return
        left=[];right=[]
        while v:
            left.append(v[0]<<(len(v)-1));right.append(v[-1]<<(len(v)-1))
            v=[x+y for x,y in zip(v,v[1:])]
        visit(left,l,(l+r)/2,level+1);visit(right[::-1],(l+r)/2,r,level+1)
    visit(c,-1.,1.,0)
    return out
def refcrit(rank):
    # Independent inversion of a Student tail via Simpson-free integration of (1-s^2)^138.
    with localcontext() as ctx:
        ctx.prec=68
        a=Decimal(0);b=Decimal(12);n=138
        co=[Decimal(comb(n,k)*(-1)**k)/(2*k+1) for k in range(n+1)]
        total=sum(co)
        for _ in range(125):
            x=(a+b)/2;s=x/(278+x*x).sqrt()
            f=co[-1]
            for t in co[-2::-1]:f=t+s*s*f
            if 1-s*f/total>Decimal(rank)/(20*M):a=x
            else:b=x
        return F((a+b)/2)
def oracle(d,pars,L,ids):
    crit={i:refcrit(i) for i in [L,H-1,H,M]}
    assert max(abs(float(v)-d.crit[k-1]) for k,v in crit.items())<1e-11
    def fixed(j,k,yes):
        p=poly(pars[j],crit[k])
        assert not roots(p) and (p[0]>0)==yes
    fixed(0,L,True);fixed(H,M,False)
    inside=set();cross={}
    for j in range(L,H):
        fixed(j,H-1,False)
        p=poly(pars[j],crit[H])
        if sum(c*(-1)**i for i,c in enumerate(p))>0:inside.add(j)
        for x,s in roots(p):
            cross.setdefault((x,s),[]).append(j)
    assert len(inside)<H-L
    events=[]
    for (x,s),drivers in sorted(cross.items()):
        before=len(inside)==H-L
        if s>0:inside.update(drivers)
        else:inside.difference_update(drivers)
        if before!=(len(inside)==H-L):
            events.append(dict(t=pos(x,d.kind),direction=s,drivers=sorted(map(int,ids[drivers]))))
    assert len(inside)<H-L
    return events
def run(name,kind):
    d,pars,L,ids=fixture(name,kind)
    expected=oracle(d,pars,L,ids)
    assert len(expected)==(0 if name=='disjoint' else 2)
    team=sorted(map(int,ids[L:H]))
    err=0
    for t in np.linspace(0,1,33):
        ix=list(range(H+1))
        a=d.stat(t,ids[ix]);b=[B/se(coord(t,kind),A,G) for B,A,G in pars[:H+1]]
        err=max(err,float(np.abs(a-b).max()))
    assert err<2e-11,err
    print('oracle',name,kind,L,expected,'qr_diff',err,flush=True)
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        engine.TMP=Path(tmp)
        engine.mark=lambda:'fresh'
        engine.tile.data=d;engine.tile.C=engine.critical(d);engine.tile.stamp='fresh'
        ev=[];gaps=[];active=[];tick=time.perf_counter()
        for i in range(16):
            row=engine.tile((kind,i,16))
            for part in engine.leaves(kind,i,16,'fresh'):
                ev+=part['events'];gaps+=part['gaps'];active.append(len(part['ids']))
        sec=time.perf_counter()-tick
    print('solver',name,kind,ev,gaps,'secs',sec,flush=True)
    easy=[e for e in expected if len(e['drivers'])==1]
    ties=[e for e in expected if len(e['drivers'])>1]
    assert len(ev)==len(easy) and len(gaps)==len(ties)
    for e,r in zip(easy,ev):
        assert r['left']<=e['t']<=r['right'] and r['right']-r['left']<=4e-9
        assert r['trigger']==e['drivers'][0] and r['direction']==e['direction'] and r['genes']==team
        assert (r['old'],r['new'])==((L,H) if e['direction']==1 else (H,L))
        for key in ('left','right'):
            true=np.zeros(M,bool)
            true[ids[:(H if (key=='left')==(e['direction']==-1) else L)]]=True
            assert np.array_equal(d.mask(r[key]),true)
    for gap,e in zip(gaps,ties):assert gap[0]<=e['t']<=gap[1]
    grid={}
    for n in GRID:
        tick=time.perf_counter()
        calls=np.array([d.mask(t) for t in np.linspace(0,1,n)])
        elapsed=time.perf_counter()-tick
        target=np.zeros_like(calls);target[:,ids[:L]]=True
        for j,t in enumerate(np.linspace(0,1,n)):
            if expected and expected[0]['t']<=t<=expected[1]['t']:target[j,team]=True
        assert np.array_equal(target,calls)
        grid[n]=dict(seconds=elapsed,events=int(np.any(calls[1:]!=calls[:-1],1).sum()))
    out=dict(case=name,kind=kind,truth=expected,solver=ev,unresolved=gaps,team=team,L=L,H=H,
             seconds=sec,grid=grid,active=active,qr_diff=err,tested=M,n=N,df=N-D)
    save=HERE/'reports';save.mkdir(exist_ok=True)
    (save/f'{name}_{kind}.json').write_text(json.dumps(out,indent=2))
    print('PASS',name,kind,sec,grid[101],flush=True)
if __name__=='__main__':
    assert __debug__
    for name in sys.argv[1:] or ['needle','wide','solo','disjoint','tie']:
        for kind in ['linear','logratio']:run(name,kind)

