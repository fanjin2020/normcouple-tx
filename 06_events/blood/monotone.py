"""Post hoc mechanistic check: monotonicity of every moving member over a list round trip."""
from verify import *
from fractions import Fraction as Q
def bounds(q):
    a=arb(q.numerator)/q.denominator
    return a
def check(poly,l,r,dep=0):
    f,v,u=poly
    x=bounds(l).union(bounds(r))
    if v(x)>0 and f(x)>0:
        g=u(x)
        if g>0:return {1},1
        if g<0:return {-1},1
    if dep==14:return {0},1
    c=(l+r)/2
    left,n=check(poly,l,c,dep+1)
    right,m=check(poly,c,r,dep+1)
    return left|right,n+m
def solve(kind):
    d=Data(kind)
    n=64 if kind=='refit' else 32
    pulses=pd.read_csv(OUT/(kind+'_returns.csv'))
    ev=pd.read_csv(OUT/(kind+'_isolated.csv'),float_precision='round_trip').set_index('event')
    fits=pd.read_csv(OUT/(kind+'_return_fits.csv'),float_precision='round_trip')
    ids={g:i for i,g in enumerate(d.genes)}
    cache={};symbols=[]
    def testing(genes,left,right):
        idx=[ids[g] for g in genes]
        signs=[set() for _ in genes];steps=np.zeros(len(genes),int)
        for block in range(int(left*n),min(int(right*n)+1,n)):
            key=block,tuple(idx)
            if key not in cache:
                with np.load(path(kind,block,n,11)) as z:
                    assert z['sig'].item()==sign()
                    pairs=polynomials(z['mid'],z['rad'],z['tail'],d.Y[:,idx])
                cache[key]=[(f,v,f.derivative()*v-f*v.derivative()) for f,v in pairs]
            L=max(Q(-1),2*n*left-2*block-1);R=min(Q(1),2*n*right-2*block-1)
            assert L<=R
            for j,poly in enumerate(cache[key]):
                s,c=check(poly,L,R)
                signs[j]|=s;steps[j]+=c
        return ['unresolved' if 0 in s or not s else 'falling' if s=={1} else 'rising' if s=={-1} else 'both' for s in signs],steps
    for z in pulses.itertuples(index=False):
        assert z.second==z.first+1 and z.gain_first
        before=ev.loc[z.first];after=ev.loc[z.second]
        genes=z.members.split(';')
        p=fits[fits.first_event==z.first]
        T={a:Q(float(p[p.position==a].t.iloc[0])) for a in ('before','inside','after')}
        assert T['before']<before.t_left<before.t_right<T['inside']<after.t_left<after.t_right<T['after']
        sig,count=testing(genes,T['before'],T['after'])
        j=int(40*before.t_left)
        assert j==int(40*after.t_right)
        cell,visits=testing(genes,Q(j,40),Q(j+1,40))
        for g,s,b,c,v in zip(genes,sig,cell,count,visits):
            role='enters' if g==z.trigger_before else 'exits' if g==z.trigger_after else 'follows'
            q=p[p.gene==g].set_index('position')
            raw=q.loc[['before','inside','after']].raw_p.to_numpy()
            if s=='falling':assert raw[0]>raw[1]>raw[2] and role!='exits'
            if s=='rising':assert raw[0]<raw[1]<raw[2] and role!='enters'
            assert q.loc[['before','inside','after']].selected.to_list()==[0,1,0]
            if b in ('falling','rising') and s in ('falling','rising'):assert b==s
            symbols.append(dict(kind=kind,first=z.first,gene=g,role=role,start=float(T['before']),end=float(T['after']),
               p_direction=s,subintervals=int(c),cell_start=j/40,cell_end=(j+1)/40,cell_p_direction=b,cell_subintervals=int(v)))
    f=pd.DataFrame(symbols)
    f.to_csv(OUT/(kind+'_monotonicity.csv'),index=False)
    return dict(episodes=int(f['first'].nunique()),members=len(f),unique_members=int(f.gene.nunique()),
       direction=f.p_direction.value_counts().to_dict(),cell_direction=f.cell_p_direction.value_counts().to_dict(),
       full_episodes_verified=sum(all(v in ['rising','falling'] for v in q.p_direction) for _,q in f.groupby('first')),
       full_cells_verified=sum(all(v in ['rising','falling'] for v in q.cell_p_direction) for _,q in f.groupby('first')))
if __name__=='__main__':
    s={k:solve(k) for k in ['refit','linear']};print(s,flush=True);save('monotone',s)
