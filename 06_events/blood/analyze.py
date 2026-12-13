"""Reconcile event-level, endpoint and grid labels. Keep all repeated entries."""
from inputs import *
from math import isclose
def get(n):return json.loads((OUT/(n+'.json')).read_text())
def eq(e):return (e['trigger'],e['old'],e['new'],e['direction'],tuple(e['genes']))
def count(t):return {str(k):v for k,v in sorted(Counter(t).items())}
def path_analysis(kind):
    d=Data(kind);ids=d.genes
    blocks=get(kind+'_verify')
    assert len(blocks)==(64 if kind=='refit' else 32)
    assert all(b['idx']==i and not b['gaps'] for i,b in enumerate(blocks))
    v=[e for b in blocks for e in b['events']]
    old=get(kind+'_5e-08');tight=get(kind+'_5e-09')
    native=pd.read_csv(OUT/(kind+'_events_native.csv'))
    ref=pd.read_csv(OUT/(kind+'_events.csv'))
    assert len(v)==len(old['events'])==len(native)==len(ref) and not old['gaps'] and native.ok.all()
    assert not any(a['right']>=b['left'] for a,b in zip(v,v[1:]))
    for i,(a,b) in enumerate(zip(v,old['events'])):
        assert eq(a)==eq(b) and a['left']<=b['right'] and a['right']>=b['left']
        assert a['trigger'] in a['genes'] and len(a['genes'])==abs(a['new']-a['old'])
        assert native.trigger[i]==ids[a['trigger']]==ref.trigger[i] and native.n[i]==len(a['genes'])
        assert native.actual_old[i]==a['old'] and native.actual_new[i]==a['new']
        assert native.left_margin[i]*native.right_margin[i]<0
        assert abs(ref.left[i]-b['left'])<1e-14 and abs(ref.right[i]-b['right'])<1e-14
    def overlaps(a,b):return a['left']<=b['right'] and b['left']<=a['right']
    assert all(any(eq(a)==eq(b) and overlaps(a,b) for b in v) for a in tight['events'])
    assert all(any(eq(a)==eq(b) and overlaps(a,b) for b in tight['events']) or
               any(a['left']<=r and a['right']>=l for l,r in tight['gaps']) for a in v)
    pp=d.p(0);pn=d.p(1)
    h=bh(pp)<=.05;end=bh(pn)<=.05
    base=h.copy()
    gains=np.flatnonzero(end&~base)
    own={}
    for i in np.flatnonzero(end!=base):
        test=pp.copy();test[i]=pn[i]
        own[i]=int((bh(test)[i]<=.05)!=end[i])
    peer=pd.read_csv(ARCH/'all59'/'peer_witnesses.csv',index_col=0)
    assert len(own)==339==len(peer) and len(gains)==312
    assert {ids[i]:u for i,u in own.items()}=={k:int(u>0) for k,u in peer.minimum_peers.items()}
    pos=[];events=[];rows=[]
    for j,e in enumerate(v):
        pos.append((e['left']+e['right'])/2)
        ix=e['genes'];direct=e['direction']==1;g=e['trigger']
        assert np.all(h[ix]!=direct) and h.sum()==e['old']
        h[ix]=direct
        assert h.sum()==e['new']
        events.append(dict(event=j+1,t_left=e['left'],t_right=e['right'],old=e['old'],new=e['new'],
                           trigger=ids[g],n=len(ix),co_switched=len(ix)-1,members=';'.join(ids[ix])))
        for i in ix:rows.append(dict(event=j+1,index=i,gene=ids[i],direction='gain' if direct else 'loss',
                    t=pos[-1],trigger=ids[g],passenger=int(i!=g),endpoint_peer=own.get(i,None)))
    assert np.array_equal(h,end)
    ev=pd.DataFrame(events);tran=pd.DataFrame(rows)
    ev.to_csv(OUT/(kind+'_isolated.csv'),index=False);tran.to_csv(OUT/(kind+'_transitions.csv'),index=False)
    gainrows=tran[tran.direction=='gain']
    # Fix the primary estimand: final entry before endpoint B. Also display the first entry.
    first=gainrows.drop_duplicates('index',keep='first').set_index('index').loc[gains]
    last=gainrows.drop_duplicates('index',keep='last').set_index('index').loc[gains]
    endpoint=last.endpoint_peer.to_numpy(int)
    assert endpoint.sum()==109
    frame=pd.DataFrame(dict(gene=ids[gains],endpoint_peer=endpoint,first_passenger=first.passenger.values,
                        last_passenger=last.passenger.values,first_t=first.t.values,last_t=last.t.values,
                        trigger_at_last=last.trigger.values))
    local=last.passenger.to_numpy()
    def tab(a,b):return [[int(np.sum((a==u)&(b==v))) for v in range(2)] for u in range(2)]
    summary=dict(events=len(v),up_events=int((ev.new>ev.old).sum()),down_events=int((ev.new<ev.old).sum()),
        transitions=len(tran),distinct=int(tran.gene.nunique()),multi_events=int((ev.n>1).sum()),
        followers=int(tran.passenger.sum()),event_sizes=count(ev.n),switches_per_gene=count(tran.gene.value_counts()),
        transitions_by_direction=count(tran.direction),repeat_endpoint_gains=int(np.sum(first.event.values!=last.event.values)),
        first_vs_last_disagreements=int(sum(first.passenger.values!=local)),max_width=float(max(ev.t_right-ev.t_left)),
        min_event_gap=float(np.min(ev.t_left.values[1:]-ev.t_right.values[:-1])),
        max_event=events[ev.n.idxmax()],endpoint_vs_passenger=tab(endpoint,local),
        n_diff=int(sum(endpoint!=local)),arb_gaps=0,tight_float_gaps=len(tight['gaps']),
        native_replay_events=len(native),grid=[])
    # Independently refit each sampled position. No access to the event labels when computing the grid calls.
    cache={};traj=np.load(OUT/'grid41.npy')
    for n in [2,5,21,41,101,201]:
        masks=[];grid_labels={};uplist=0;dnlist=0;shadow=base.copy();nex=0;post=[]
        for j in range(n):
            t=j/(n-1)
            if t not in cache:cache[t]=d.p(t)
            p=cache[t]
            if kind=='refit' and n==41:require(p,traj[j],1e-11)
            x=bh(p)<=.05
            while nex<len(v) and v[nex]['right']<t:
                shadow[v[nex]['genes']]=v[nex]['direction']==1;nex+=1
            assert nex==len(v) or v[nex]['left']>t
            assert np.array_equal(x,shadow),(kind,n,t)
            if j:
                for i in np.flatnonzero(x!=prev):
                    if x[i]:
                        uplist+=1
                        z=p0.copy();z[i]=p[i]
                        grid_labels[i]=int(bh(z)[i]>.05)
                    else:dnlist+=1
            p0,prev=p,x;masks.append(x)
        assert set(gains)<=grid_labels.keys()
        a=np.array([grid_labels[k] for k in gains])
        frame['peer_grid_'+str(n)]=a
        switches=np.any(np.asarray(masks)!=base,axis=0)
        summary['grid'].append(dict(n=n,selected_gain_peers=int(sum(a)),observed_genes=int(sum(switches)),
            all_transitions=uplist+dnlist,endpoint_label_diff=int(sum(a!=endpoint)),
            local_label_diff=int(sum(a!=local)),grid_vs_local=tab(a,local),endpoint_vs_grid=tab(endpoint,a)))
    if kind=='refit':
        assert summary['grid'][3]['endpoint_vs_grid']==[[137,66],[64,45]]
        assert sum(frame.peer_grid_41!=frame.peer_grid_21)==81
    save(kind+'_summary',summary)
    frame.to_csv(OUT/(kind+'_gains.csv'),index=False)
    print(kind,json.dumps(summary,default=lambda v:v.item()),flush=True)
    return frame,tran
if __name__=='__main__':
    a,x=path_analysis('refit');b,y=path_analysis('linear')
    assert (a.gene==b.gene).all()
    comparison=dict(same_switchers=set(x.gene)==set(y.gene),different_passenger=int((a.last_passenger!=b.last_passenger).sum()),
                different_trigger=int((a.trigger_at_last!=b.trigger_at_last).sum()),differences_in_first=int((a.first_passenger!=b.first_passenger).sum()))
    print(comparison);save('between_paths',comparison)
