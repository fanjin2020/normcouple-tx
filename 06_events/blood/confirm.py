"""Post hoc independent derivative spot checks, round-trip accounting and exact counterexample."""
from audit import *
from truth import Q,oracle,detect,ball_retry,grid
def demo():
    # x_i=m p_i / alpha. No component turns around anywhere. Here x4=5 always fails rank 4.
    ans=[]
    for name,l,r in [('wide',Q(2,5),Q(3,5)),('short',Q(431739,10**6),Q(431765,10**6)),
                     ('touch',Q(4317,10000),Q(4317,10000)),('no_overlap',Q(3,5),Q(2,5))]:
        x=[[Q(1,2)],[3+l/2,Q(-1,2)],[3-r/2,Q(1,2)],[Q(5)]]
        truth,state=oracle(x,sorted(set((l,r))))
        def expected(t):return {0,1,2} if l<=t<=r else {0}
        for t in [0,1,l,r,(l+r)/2]:assert state(t)==expected(t)
        for alg in [detect,ball_retry]:
            found,gaps,nodes=alg(x,4e-9)
            if l<r:
                assert [(e.trigger,e.old,e.new,e.genes) for e in found]==[(1,1,3,[1,2]),(2,3,1,[1,2])] and not gaps
                assert all(e.left<=t<=e.right for e,t in zip(found,(l,r)))
            elif l==r:assert not found and any(a<=l<=b for a,b in gaps)
            else:assert not found and not gaps
        ans.append(dict(name=name,left=str(l),right=str(r),roots=len(truth),detected=len(found),
              grid41=grid(state,41),unresolved=len(gaps)>0))
    return ans
def score_complex(d,t,idx):
    # Differentiate normal equations along an imaginary step, never conjugating the imaginary term.
    D=d.design(t+1e-18j);Y=d.Y[:,idx]
    C=np.linalg.solve(D.T@D,D.T)
    w=C[1];b=w@Y;H=D@C
    scaled=(Y-H@Y)*(w/(1-np.diag(H)))[:,None]
    s=b*b/np.sum(scaled*scaled,axis=0)
    return s.real,s.imag/1e-18
def validate(kind):
    d=Data(kind)
    M=pd.read_csv(OUT/(kind+'_monotonicity.csv'),float_precision='round_trip')
    H=pd.read_csv(OUT/(kind+'_isolated.csv'),float_precision='round_trip').set_index('event')
    P=pd.read_csv(OUT/(kind+'_returns.csv'))
    N=pd.read_csv(OUT/(kind+'_events_native.csv')).set_index('event')
    ids={x:i for i,x in enumerate(d.genes)}
    assert len(set(P['first'])|set(P['second']))==2*len(P)
    xq=0;min_deriv=np.inf;diff=0.
    for row in P.itertuples(index=False):
        frame=M[M['first']==row.first];assert len(frame)==row.n and frame.gene.is_unique
        assert set(frame.gene)==set(row.members.split(';'))
        assert N.loc[row.first,'left_margin']>0>N.loc[row.first,'right_margin']
        assert N.loc[row.second,'left_margin']<0<N.loc[row.second,'right_margin']
        assert N.loc[row.first,'trigger']==row.trigger_before!=row.trigger_after==N.loc[row.second,'trigger']
        assert N.loc[row.first,'actual_old']==N.loc[row.second,'actual_new']
        assert N.loc[row.first,'actual_new']==N.loc[row.second,'actual_old']
        ix=[ids[x] for x in frame.gene]
        a=frame.iloc[0]
        grid=np.linspace(a.cell_start,a.cell_end,11)
        expect=np.where(frame.cell_p_direction=='falling',1,-1)
        assert all(frame.cell_p_direction.isin(['falling','rising']))
        assert all(frame.p_direction==frame.cell_p_direction)
        for t in list(grid)+[H.loc[row.first,'t_left'],H.loc[row.first,'t_right'],H.loc[row.second,'t_left'],H.loc[row.second,'t_right']]:
            v,g=score_complex(d,t,ix)
            b,s=d.fit(t,ix)
            diff=max(diff,require(v,(b/s)**2,1e-8))
            assert np.array_equal(np.sign(g),expect)
            xq+=len(ix);min_deriv=min(min_deriv,min(abs(g)))
        assert row.miss41==1 and row.distinct==1
    misses=read('audit')[kind]['unobserved41']
    return dict(pairs=len(P),different_triggers=int(P.distinct.sum()),grid41_unseen_transitions=misses,
                transitions_in_pairs=2*int(P.n.sum()),checks=xq,min_abs_derivative=float(min_deriv),max_score_diff=float(diff))
if __name__=='__main__':
    z={'toy':demo(),**{k:validate(k) for k in ['refit','linear']}}
    save('confirm',z);print(z)
