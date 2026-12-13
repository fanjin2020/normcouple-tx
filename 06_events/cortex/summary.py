"""Reconstruct all decisions and grid observations. Scan every adjacent pair, including singletons."""
from base import *
from math import floor
def grid_count(ev,k):
    z=Counter()
    for e in ev:
        b=floor((k-1)*e['left'])
        assert b==floor((k-1)*e['right']) and (k-1)*e['left']!=b
        for j in e['genes']:z[b,j]+=1
    return sum(n%2 for n in z.values()),len(set(j for (b,j),n in z.items() if n%2))
def summarize(kind):
    data=Data(kind);genes=data.genes
    src=get(kind+'_search')
    assert not src['gaps']
    ev=src['events'];seen=defaultdict(list);events=[];moves=[];states=[]
    g=np.load(TMP/(kind+'_masks.npy'));base=g[0];final=g[-1]
    state=base.copy();states.append(np.packbits(state))
    peers={v['gene']:int(v['minimum_peers']) for v in read(ARC/'peer_witnesses.csv')}
    oldclass={v['gene']:v['class'] for v in read(LINUX/'paths'/kind/'gene_classes.csv.gz')}
    for i,e in enumerate(ev,1):
        members=e['genes'];trigger=e['trigger'];sgn=e['direction'];h=sgn==1
        assert trigger in members and state.sum()==e['old'] and np.all(state[members]!=h)
        state[members]=h;states.append(np.packbits(state))
        assert state.sum()==e['new'] and len(members)==abs(e['old']-e['new'])
        events.append(dict(event=i,left=e['left'],right=e['right'],old=e['old'],new=e['new'],n=len(members),
            trigger=genes[trigger],members=';'.join(genes[members])))
        for j in members:
            z=dict(gene=genes[j],event=i,change='gain' if h else 'loss',trigger=genes[trigger],passenger=int(j!=trigger))
            moves.append(z);seen[j].append(z)
    assert np.array_equal(state,final)
    np.save(TMP/(kind+'_states.npy'),np.array(states))
    oldunknown=[];out=[];roster=[]
    for j,gene in enumerate(genes):
        sw=seen.get(j,[])
        newclass='witnessed' if sw else 'always_selected' if base[j] else 'never_selected'
        if oldclass[gene]=='unresolved':oldunknown.append((gene,newclass))
        else:assert newclass==oldclass[gene],(gene,newclass,oldclass[gene])
        roster.append(dict(gene=gene,TMM=int(base[j]),MRN=int(final[j]),previous=oldclass[gene],current=newclass,
                   moves=len(sw),trigger_count=sum(1-v['passenger'] for v in sw)))
        if final[j]!=base[j]:
            assert len(sw)%2==1 and sw[-1]['change']==sw[0]['change']
            out.append(dict(gene=gene,direction=sw[-1]['change'],moves=len(sw),min_peers=peers[gene],endpoint_peer=int(peers[gene]>0),
                     first_passenger=sw[0]['passenger'],last_passenger=sw[-1]['passenger'],
                     first_trigger=sw[0]['trigger'],last_trigger=sw[-1]['trigger']))
        else:assert len(sw)%2==0
    assert len(out)==len(peers)==817
    write(OUT/(kind+'_events.csv'),events);write(OUT/(kind+'_moves.csv'),moves)
    write(OUT/(kind+'_classes.csv'),roster);write(OUT/(kind+'_endpoint.csv'),out)
    eend=np.array([e['right'] for e in ev])
    for i,h in enumerate(g):
        b=int(np.searchsorted(eend,i/200))
        assert b==len(ev) or ev[b]['left']>i/200
        assert np.array_equal(np.packbits(h),states[b])
    grids=[]
    for x in read(OUT/'grid_refits.csv'):
        if x['kind']!=kind:continue
        n=int(x['n']);cnt,distinct=grid_count(ev,n)
        assert (cnt,distinct)==(int(x['changes']),int(x['genes']))
        grids.append(dict(n=n,changes=cnt,missed=len(moves)-cnt))
    pulses=[]
    for i,(a,b) in enumerate(zip(ev,ev[1:])):
        same=np.array_equal(states[i],states[i+2])
        assert same==(a['genes']==b['genes'])
        if not same:continue
        pre=ev[i-1]['right'] if i else 0;post=ev[i+2]['left'] if i+2<len(ev) else 1
        row=dict(first=i+1,second=i+2,direction='entry' if a['direction']>0 else 'exit',n=len(a['genes']),
            trigger1=genes[a['trigger']],trigger2=genes[b['trigger']],different=int(a['trigger']!=b['trigger']),
            old=a['old'],middle=a['new'],before=(pre+a['left'])/2,inside=(a['right']+b['left'])/2,after=(b['right']+post)/2,
            duration_lower=b['left']-a['right'],duration_upper=b['right']-a['left'],members=';'.join(genes[a['genes']]))
        for k in GRIDS:
            row['miss'+str(k)]=int(floor(a['right']*(k-1))==floor(b['left']*(k-1)))
        pulses.append(row)
    write(OUT/(kind+'_roundtrips.csv'),pulses)
    def contrasts(rows):
        return dict(n=len(rows),endpoint_first=sum(w['endpoint_peer']!=w['first_passenger'] for w in rows),
            endpoint_last=sum(w['endpoint_peer']!=w['last_passenger'] for w in rows),first_last=sum(w['first_passenger']!=w['last_passenger'] for w in rows),
            tab=[[sum(w['endpoint_peer']==u and w['last_passenger']==v for w in rows) for v in range(2)] for u in range(2)])
    pst=dict(n=len(pulses),entries=sum(y['direction']=='entry' for y in pulses),multiple=sum(y['n']>1 for y in pulses),
        distinct_triggers=sum(y['different'] for y in pulses),member_occurrences=sum(y['n'] for y in pulses),
        different_genes=len({g for row in pulses for g in row['members'].split(';')}),
        distinct_events=len({r[k] for r in pulses for k in ['first','second']}),
        miss={str(k):sum(y['miss'+str(k)] for y in pulses) for k in GRIDS},
        miss41_moves=2*sum(y['n'] for y in pulses if y['miss41']),
        largest=max(y['n'] for y in pulses))
    result=dict(events=len(ev),up=sum(e['direction']==1 for e in ev),max_jump=max(e['n'] for e in events),
       changes=len(moves),entries=sum(z['change']=='gain' for z in moves),followers=sum(z['passenger'] for z in moves),
       multi_events=sum(z['n']>1 for z in events),genes=len(seen),repeated=sum(len(a)>1 for a in seen.values()),
       max_repetitions=max(map(len,seen.values())),width=max(a['right']-a['left'] for a in ev),
       min_spacing=min(b['left']-a['right'] for a,b in zip(ev,ev[1:])),classification=dict(Counter(v['current'] for v in roster)),
       old_unresolved=oldunknown,grids=grids,pulses=pst,endpoint=contrasts(out),single=contrasts([x for x in out if x['moves']==1]),
       direction={k:contrasts([x for x in out if x['direction']==k]) for k in ['gain','loss']})
    save(kind+'_summary',result);print(kind,result,flush=True)
    return out,set(seen)
if __name__=='__main__':
    a,x=summarize('linear');b,y=summarize('logratio')
    assert [v['gene'] for v in a]==[v['gene'] for v in b]
    def comp(s):return dict(n=len(s),first=sum(u['first_passenger']!=v['first_passenger'] for u,v in s),
        last=sum(u['last_passenger']!=v['last_passenger'] for u,v in s),triggers=sum(u['last_trigger']!=v['last_trigger'] for u,v in s))
    z=list(zip(a,b))
    joint=dict(union=len(x|y),both=len(x&y),stable=M-len(x|y),endpoint=comp(z),once=comp([(u,v) for u,v in z if u['moves']==v['moves']==1]))
    print(joint);save('joint',joint)
