"""Isolate all simple BH events. Outward comparison by sorted endpoint bounds."""
from narrow import *
from math import nextafter,inf
from concurrent.futures import ProcessPoolExecutor
def limits(C):
    return np.array([[nextafter(float(x.lower()),-inf),nextafter(float(x.upper()),inf)] for x in C]).T
def solve(P,k,ids,C,num,i,tol=4e-9,budget=20000):
    events=[];gaps=[];nodes=0
    if not P:return events,gaps,nodes
    low,high=limits(C[k:k+len(ids)])
    def time_of(u):return (i+.5+.5*u)/num
    def visit(l,r,depth):
        nonlocal nodes
        nodes+=1
        x=arb((l+r)*.5,(r-l)*.5)
        vals=[(a(x),b(x)) for a,b in P]
        if all(v>0 for _,v in vals):
            lo,hi=limits([p/v for p,v in vals])
            sure=np.flatnonzero(np.sort(lo)[::-1]>high)
            may=np.flatnonzero(np.sort(hi)[::-1]>=low)
            a=sure[-1]+1 if len(sure) else 0
            b=may[-1]+1 if len(may) else 0
            assert a<=b
            if a==b:return
            if len(may)==1 or may[-2]<a:
                h=hi>=low[b-1]
                u=np.flatnonzero(h&(lo<=high[b-1]))
                if len(u)==1:
                    j=u[0]
                    g=P[j][0]-P[j][1]*C[k+b-1]
                    z=g.derivative()(x)
                    if z>0 or z<0:
                        d=1 if z>0 else -1
                        gl=g(arb(l))*d;gr=g(arb(r))*d
                        if gl>0 or gr<0:return
                        if gl<0 and gr>0:
                            L,R=l,r
                            while time_of(R)-time_of(L)>tol:
                                c=(L+R)*.5;gc=g(arb(c))*d
                                if gc>0:R=c
                                elif gc<0:L=c
                                else:
                                    cl=(c+L)*.5;cr=(R+c)*.5
                                    if g(arb(cl))*d<0 and g(arb(cr))*d>0:L,R=cl,cr
                                    else:break
                            if time_of(R)-time_of(L)<=tol:
                                y=lo>high[a-1] if a else np.zeros(len(P),bool)
                                assert y.sum()==a and h.sum()==b and h[j] and not y[j] and np.all(~y|h)
                                old,new=(a,b) if d==1 else (b,a)
                                events.append(dict(left=time_of(L),right=time_of(R),direction=d,old=int(old+k),
                                      new=int(new+k),trigger=int(ids[j]),genes=ids[h&~y].tolist()))
                                return
        if depth>=36 or time_of(r)-time_of(l)<tol/4 or nodes>budget:
            if gaps and gaps[-1][1]==time_of(l):gaps[-1][1]=time_of(r)
            else:gaps.append([time_of(l),time_of(r)])
            return
        m=(l+r)*.5;visit(l,m,depth+1);visit(m,r,depth+1)
    visit(-1.,1.,0)
    return events,gaps,nodes
def mark():
    return hashlib.sha256(''.join(sha(f) for f in [ROOT/'base.py',ROOT/'jets.py',ROOT/'narrow.py',ROOT/'search.py',BLOOD/'operators.py',OUT/'baseline.json']).encode()).hexdigest()
def name(kind,i,n):return TMP/f'{kind}_{n}_{i}.json'
def encode(p):
    return [[v.str(27) for v in f.coeffs()] for f in p]
def decode(obj):
    return tuple(arb_poly([arb(a) for a in vals]) for vals in obj)
def tile(task):
    kind,i,n=task
    start=time.perf_counter()
    if not hasattr(tile,'data'):
        tile.data=Data(kind);tile.C=critical(tile.data);tile.stamp=mark()
    d=tile.data;d.kind=kind
    stamp=tile.stamp;dest=name(kind,i,n)
    if dest.is_file():
        z=json.loads(dest.read_text())
        if z['mark']==stamp and not z['gaps']:return z['brief']
    try:
        order=15 if n<=16 else 13
        x=box(d,i/n,(i+1)/n,order)
        k,ix,lo,hi=screen(x,d)
        offset,ids=narrow(x,d,k,ix,(i+.5)/n,.5/n)
        for t in (i/n,(i+.5)/n,(i+1)/n):
            s=d.stat(t)
            assert np.all((lo<=s)&(s<=hi))
            h=bh_score(s,d.crit)
            assert int(h.sum()-h[ids].sum())==offset
        pp=[]
        for j in range(0,len(ids),48):pp.extend(pairs(x,d.Y[:,ids[j:j+48]]))
        ev,gaps,nodes=solve(pp,offset,ids,tile.C,n,i)
        if gaps and n<128:
            raise ArithmeticError('refine nonisolated')
        block=dict(kind=kind,i=i,n=n,mark=stamp,order=order,k=offset,ids=ids.tolist(),events=ev,gaps=gaps,nodes=nodes,
            polys=[encode(p) for p in pp],coarse=len(ix))
        block['brief']=[kind,i,n,len(ids),len(ev),len(gaps),nodes,round(time.perf_counter()-start,2)]
    except (ArithmeticError,ZeroDivisionError,ValueError) as e:
        if n>=128:raise
        print('subdivide',kind,i,n,str(e)[:90],flush=True)
        children=[tile((kind,2*i+u,n*2)) for u in range(2)]
        block=dict(kind=kind,i=i,n=n,mark=stamp,children=children,gaps=[])
        block['brief']=[kind,i,n]+[sum(a[j] for a in children) for j in range(3,7)]+[round(time.perf_counter()-start,2)]
    dest.write_text(json.dumps(block,separators=(',',':')))
    return block['brief']
def leaves(kind,i,n,stamp):
    z=json.loads(name(kind,i,n).read_text());assert z['mark']==stamp
    if 'children' in z:
        for j in range(2):yield from leaves(kind,i*2+j,n*2,stamp)
    else:yield z
def iterblocks(kind):
    s=mark()
    for i in range(16):yield from leaves(kind,i,16,s)
def finalize(kind):
    a=0;bs=[];ev=[];gaps=[]
    for z in iterblocks(kind):
        assert z['i']/z['n']==a
        a=(z['i']+1)/z['n']
        ev+=z['events'];gaps+=z['gaps'];bs.append(z['brief'])
    assert a==1 and all(x['right']<y['left'] for x,y in zip(ev,ev[1:]))
    assert all(e['right']-e['left']<=4e-9 for e in ev)
    save(kind+'_search',dict(events=ev,gaps=gaps,blocks=bs,mark=mark()))
    print('complete',kind,len(bs),len(ev),len(gaps),flush=True)
if __name__=='__main__':
    dirs()
    with ProcessPoolExecutor(max_workers=int(sys.argv[1])) as pool:
        for r in pool.map(tile,[(kind,i,16) for kind in KINDS for i in range(16)]):
            print(r,flush=True)
    for k in KINDS:finalize(k)
