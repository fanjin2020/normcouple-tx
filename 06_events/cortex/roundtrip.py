"""Check every consecutive return, not just visually striking examples."""
from search import *
from fractions import Fraction as F
def ball(t):return arb(t.numerator)/t.denominator
def sign_on(pair,left,right,depth=0):
    f,v,num=pair
    u=ball(left).union(ball(right));z=num(u)
    if v(u)>0 and f(u)>0:
        if z>0:return {1}
        if z<0:return {-1}
    if depth>=16:return {0}
    x=(left+right)/2
    return sign_on(pair,left,x,depth+1)|sign_on(pair,x,right,depth+1)
def dscore(d,t,ix):
    # Imaginary-step differentiation of complex analytic extension; use transpose not adjoint.
    x=d.design(float(t)+1e-18j);y=d.Y[:,ix]
    Q=np.linalg.solve(x.T@x,x.T);h=(x*Q.T).sum(1)
    W=Q[1];err=y-x@(Q@y)
    z=(W@y)**2/np.sum((err*(W/(1-h))[:,None])**2,axis=0)
    return z.real,z.imag/1e-18
class Test:
    def __init__(self,kind):
        self.d=Data(kind);self.blocks=list(iterblocks(kind));self.memo={};self.extra=0
    def member(self,g,b):
        key=g,b['i'],b['n']
        if key not in self.memo:
            if g in b['ids']:
                p=decode(b['polys'][b['ids'].index(g)])
            else:
                n=b['n'];i=b['i']
                x=box(self.d,i/n,(i+1)/n,b['order'])
                p=pairs(x,self.d.Y[:,[g]])[0];self.extra+=1
            f,v=p;self.memo[key]=(f,v,f.derivative()*v-f*v.derivative())
        return self.memo[key]
    def derivative(self,g,L,R):
        signs=set();width=F(0)
        for b in self.blocks:
            i,n=b['i'],b['n'];l=max(F(i,n),L);r=min(F(i+1,n),R)
            if r<=l:continue
            width+=r-l
            signs.update(sign_on(self.member(g,b),2*n*l-(2*i+1),2*n*r-(2*i+1)))
        assert width==R-L
        if len(signs-{0})==2:return 'nonmonotone'
        if 0 in signs:return 'unresolved'
        return 'decreasing' if 1 in signs else 'increasing'
def run(kind):
    test=Test(kind);d=test.d
    pul=read(OUT/(kind+'_roundtrips.csv'));events=get(kind+'_search')['events']
    states=np.load(TMP/(kind+'_states.npy'));record=[];fits=[];checks=0;diff=0.
    for j,v in enumerate(pul):
        i=int(v['first'])-1
        pre,mid,post=[float(v[z]) for z in ['before','inside','after']]
        ix=events[i]['genes']
        assert ix==events[i+1]['genes']
        t1=events[i]['left'];t2=events[i+1]['right']
        cell=int(t1*40);lo=F(cell,40);hi=F(cell+1,40)
        same=bool(lo<t1<t2<hi)
        assert same==bool(int(v['miss41']))
        for h,t in enumerate([pre,mid,post]):
            score=d.stat(t);p=prob(score);q=bh(p);call=q<=.05;rank=int(sum(call))
            assert np.array_equal(np.packbits(call),states[i+h]) and np.all(bh_score(score,d.crit)==call)
            for k in ix:
                fits.append(dict(first=i+1,position=['before','inside','after'][h],t=t,gene=d.genes[k],
                    p=p[k],q=q[k],selected=int(call[k]),rank=rank,level=rank*.05/M))
        # Derivative audit at separate points, independent of the polynomial solver.
        def checkpts(L,R):
            nonlocal checks,diff
            entries=[]
            for t in np.linspace(float(L),float(R),9):
                score,grad=dscore(d,t,ix);diff=max(diff,check(score,d.stat(t,ix)**2,1e-7))
                entries.append(grad);checks+=len(ix)
            return np.array(entries)
        inner=checkpts(pre,post);outer=checkpts(lo,hi) if same else None
        for l,g in enumerate(ix):
            direction=test.derivative(g,F(pre),F(post))
            wide=test.derivative(g,lo,hi) if same else 'different_cells'
            for u,gradient in [(direction,inner),(wide,outer)]:
                if u=='increasing':assert np.max(gradient[:,l])<0
                if u=='decreasing':assert np.min(gradient[:,l])>0
            role='both' if g==events[i]['trigger']==events[i+1]['trigger'] else 'first' if g==events[i]['trigger'] else 'second' if g==events[i+1]['trigger'] else 'follower'
            if role in ['first','second'] and direction in ['increasing','decreasing']:
                assert (direction=='decreasing')==((role=='first')==(v['direction']=='entry'))
            record.append(dict(first=i+1,gene=d.genes[g],role=role,before=pre,after=post,p_direction=direction,
                cell_lower=float(lo),cell_upper=float(hi),cell_direction=wide))
        if j%8==0:print(kind,j+1,'extra enclosures',test.extra,flush=True)
    write(OUT/(kind+'_member_directions.csv'),record)
    write(OUT/(kind+'_trip_fits.csv'),fits)
    def statistics(key):
        groups=defaultdict(list)
        for v in record:groups[v['first']].append(v[key])
        def status(choices):
            for k in ['different_cells','nonmonotone','unresolved']:
                if k in choices:return k
            return 'all_monotone'
        return dict(members=dict(Counter(v[key] for v in record)),trips=dict(Counter(status(v) for v in groups.values())))
    res=dict(focused=statistics('p_direction'),cell=statistics('cell_direction'),checks=checks,score_diff=diff,extra=test.extra)
    save(kind+'_monotone',res);print(kind,res,flush=True)
if __name__=='__main__':
    for k in KINDS:run(k)
