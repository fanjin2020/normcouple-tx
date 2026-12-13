"""Exploratory motifs only. Search all consecutive returns; allow overlapping pairs."""
from audit import *
def run(kind):
    d=Data(kind);m=len(d.genes)
    ev=pd.read_csv(OUT/(kind+'_isolated.csv'),float_precision='round_trip')
    times=ev.rename(columns={'t_left':'left','t_right':'right'}).to_dict('records')
    base=select(d.p(0));states=[base.copy()]
    for e in times:
        mask=np.isin(d.genes,e['members'].split(';'))
        assert mask.sum()==e['n']
        states.append(states[-1]^mask)
    assert np.array_equal(states[-1],select(d.p(1)))
    cols=['kind','first','second','members','n','gain_first','trigger_before','trigger_after','distinct',
          'min_length','max_length','miss41','miss101','miss201','miss1001']
    pulses=[];point_checks=[]
    for i,(a,b) in enumerate(zip(times,times[1:])):
        same=(set(a['members'].split(';'))==set(b['members'].split(';')) and a['old']==b['new'])
        assert np.array_equal(states[i],states[i+2])==same
        if not same:continue
        first=a['right'];last=b['left']
        hidden=[int(np.floor(first*k)==np.floor(last*k)) for k in [40,100,200,1000]]
        assert all(np.floor(first*k)==np.floor(a['left']*k) and np.floor(last*k)==np.floor(b['right']*k) for k in [40,100,200,1000])
        pulses.append([kind,a['event'],b['event'],a['members'],a['n'],int(a['new']>a['old']),a['trigger'],b['trigger'],
                       int(a['trigger']!=b['trigger']),last-first,b['right']-a['left'],*hidden])
        # Refit at three interior points. No assumption that right/left cutoffs are identical.
        before=times[i-1]['right'] if i>0 else 0
        after=times[i+2]['left'] if i+2<len(times) else 1
        ts=[(before+a['left'])/2,(first+last)/2,(b['right']+after)/2]
        for j,t in enumerate(ts):
            p=d.p(t);q=bh(p);x=select(p)
            assert np.array_equal(x,states[i+j]) and np.array_equal(x,q<=.05)
            for k in np.flatnonzero(states[i]^states[i+1]):
                point_checks.append(dict(kind=kind,first_event=i+1,position=['before','inside','after'][j],
                    t=t,gene=d.genes[k],raw_p=p[k],q=q[k],rank=int(x.sum()),bh_step_level=x.sum()/(20*m),
                    selected=int(x[k]),trigger1=a['trigger'],trigger2=b['trigger']))
    df=pd.DataFrame(pulses,columns=cols)
    pts=pd.DataFrame(point_checks)
    df.to_csv(OUT/(kind+'_returns.csv'),index=False);pts.to_csv(OUT/(kind+'_return_fits.csv'),index=False)
    if kind=='refit':print(pts[pts.first_event==79].to_string(index=False))
    return dict(pairs=len(pulses),multi=int(sum(df.n>1)),different=int(sum(df.distinct)),n_distinct_member_sets=int(df.members.nunique()),
       events_used=len(set(df['first'])|set(df['second'])),resolved_41=int(sum(1-df.miss41)))
if __name__=='__main__':
    res={k:run(k) for k in ['refit','linear']}
    print(res);save('returns',res)
