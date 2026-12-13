"""Project certified event locations onto denser grids; not a new round of model refits."""
from audit import read,OUT,pd,np,save
from math import floor
from collections import Counter
def check(kind):
    events=pd.read_csv(OUT/(kind+'_isolated.csv'),float_precision='round_trip')
    tran=pd.read_csv(OUT/(kind+'_transitions.csv'),float_precision='round_trip')
    A=read(kind+'_summary')
    b={r['n']:r['all_transitions'] for r in A['grid']}
    assert len(events)==A['events'] and len(tran)==A['transitions']
    tab=[]
    for n in [*b,1001,10001,100001]:
        step=n-1
        cells={e.event:floor(e.t_left*step) for e in events.itertuples(index=False)}
        # Boundaries must be separated from every bracket. Stop short of claiming a count otherwise.
        overlap=sum(floor(e.t_right*step)!=cells[e.event] or e.t_left*step==cells[e.event] for e in events.itertuples(index=False))
        if overlap:
            tab.append(dict(kind=kind,n=n,boundary_overlap=overlap));continue
        events_per_bin=Counter(cells.values())
        k=Counter((cells[e.event],e.gene) for e in tran.itertuples(index=False))
        detected=sum(v%2 for v in k.values())
        if n in b:assert b[n]==detected
        # Independently XOR the member sets for the events in each bin.
        state={}
        for e in events.itertuples(index=False):
            cell=cells[e.event];state[cell]=state.get(cell,set())^set(e.members.split(';'))
        assert sum(len(v) for v in state.values())==detected
        tab.append(dict(kind=kind,n=n,boundary_overlap=0,net_changes=detected,missed=len(tran)-detected,
            distinct=len(set.union(*state.values())),isolated_time_bins=sum(x==1 for x in events_per_bin.values()),
            grouped_time_bins=sum(x>1 for x in events_per_bin.values()),max_events_per_bin=max(events_per_bin.values())))
    times=events.set_index('event')
    hidden=[]
    for gene,z in tran.groupby('gene'):
        for i,j in zip(z.event,z.event.iloc[1:]):
            first=times.loc[i];second=times.loc[j]
            if floor(first.t_left*40)==floor(second.t_right*40):
                hidden.append(dict(gene=gene,event_from=int(i),event_to=int(j),start_bracket=[first.t_left,first.t_right],
                  end_bracket=[second.t_left,second.t_right],duration_lower=second.t_left-first.t_right,
                  duration_upper=second.t_right-first.t_left,from_trigger=first.trigger,to_trigger=second.trigger))
    return tab,min(hidden,key=lambda x:x['duration_lower'])
if __name__=='__main__':
    data=[];s={}
    for kind in ['refit','linear']:
        v,s[kind]=check(kind);data.extend(v)
    df=pd.DataFrame(data)
    df.to_csv(OUT/'resolution.csv',index=False)
    print(df.to_string(index=False));print(s)
    save('short_episodes',s)
