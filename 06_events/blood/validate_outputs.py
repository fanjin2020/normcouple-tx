"""Offline reconciliation using only the exported tables; no frozen model or data needed."""
from pathlib import Path
from collections import Counter,defaultdict
import json,csv
BASE=Path(__file__).resolve().parent/'outputs'
def rows(n):
    with (BASE/(n+'.csv')).open(encoding='utf8',newline='') as f:return list(csv.DictReader(f))
def read(n):return json.loads((BASE/(n+'.json')).read_text('utf8'))
def key(d):return (d['gene'],int(d['endpoint_peer']))
def main():
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    audit=read('audit')
    assert audit['input_hashes']==10 and len(audit['release_files'])==4 and audit['identical_tables']==11
    all_g=rows('paired_gains')
    assert len({key(u) for u in all_g})==len(all_g)==312
    cross=[]
    for k in ['refit','linear']:
        s=read(k+'_summary');es=rows(k+'_isolated');moves=rows(k+'_transitions')
        native=rows(k+'_events_native');blocks=read(k+'_verify')
        assert len(blocks)==(64 if k=='refit' else 32) and not any(b['gaps'] for b in blocks)
        ev=[e for b in blocks for e in b['events']]
        assert len(es)==len(native)==len(ev)==s['events']
        assert len(moves)==s['transitions']==audit[k]['transitions']
        assert len(set(x['gene'] for x in moves))==s['distinct']==341
        assert sum(int(u['passenger']) for u in moves)==s['followers']==len(moves)-len(es)
        changes=defaultdict(list)
        for m in moves:
            assert (m['gene']!=m['trigger'])==bool(int(m['passenger']))
            changes[int(m['event'])].append(m)
        for i,(a,b,e) in enumerate(zip(es,native,ev),1):
            assert int(a['event'])==int(b['event'])==i and b['ok'].lower()=='true'
            assert int(a['old'])==int(b['actual_old'])==e['old'] and int(a['new'])==int(b['actual_new'])==e['new']
            assert a['trigger']==b['trigger'] and set(a['members'].split(';'))=={m['gene'] for m in changes[i]}
            assert [m['gene'] for m in changes[i] if not int(m['passenger'])]==[a['trigger']]
            assert float(a['t_left'])==e['left']<e['right']==float(a['t_right'])
            assert e['right']-e['left']<=4e-9
        gains=rows(k+'_gains')
        assert len(gains)==312 and sum(int(v['endpoint_peer']) for v in gains)==109
        para=Counter((int(v['endpoint_peer']),int(v['last_passenger'])) for v in gains)
        assert [[para[i,j] for j in [0,1]] for i in [0,1]]==s['endpoint_vs_passenger']
        assert para[1,0]+para[0,1]==audit[k]['endpoint_gains']['endpoint_last']==s['n_diff']
        assert {key(v):int(v['last_passenger']) for v in gains}=={key(v):int(v['last_passenger_'+k]) for v in all_g}
        r=[v for v in rows('resolution') if v['kind']==k]
        for v in r:assert int(v['boundary_overlap'])==0 and int(v['net_changes'])+int(v['missed'])==len(moves)
        assert [int(v['net_changes']) for v in r[:6]]==[a['all_transitions'] for a in s['grid']]
        m=rows(k+'_monotonicity');f=rows(k+'_return_fits');p=rows(k+'_returns')
        assert len(m)==sum(int(x['n']) for x in p) and len(f)==3*len(m)
        assert read('confirm')[k]['checks']==len(m)*15
        for u in m:
            assert u['p_direction']==u['cell_p_direction'] in ['rising','falling']
            rec={x['position']:x for x in f if x['first_event']==u['first'] and x['gene']==u['gene']}
            vals=[rec[x] for x in ['before','inside','after']]
            assert [float(w['q'])<=.05 for w in vals]==[False,True,False]
            z=[float(w['raw_p']) for w in vals]
            assert z==sorted(z,reverse=u['p_direction']=='falling')
        assert len(p)==read('monotone')[k]['full_cells_verified']==read('confirm')[k]['different_triggers']
        cross.append(set(w['gene'] for w in moves))
        print(k,'events, changes, round trips:',len(es),len(moves),len(p))
    assert cross[0]==cross[1]
    assert sum(g['last_passenger_refit']!=g['last_passenger_linear'] for g in all_g)==audit['all']['last']==117
    direct=rows('truth_rank_results')
    assert all(not sum(int(u[j]) for j in ['extra','missed','wrong_trigger','wrong_set']) for u in direct)
    for tol in ['5e-08','5e-09']:
        valid=[x for x in direct if x['regular']=='True' and x['tol']==tol]
        assert len(valid)==38 and sum(int(x['identified']) for x in valid)==71
        assert sum(int(x['truth_transitions']) for x in valid)==424
        assert all(int(x['unresolved_regions'])==0 for x in valid)
    reg=rows('truth_hc3_oracle')
    assert len(reg)==24 and sum(int(x['n_changed']) for x in reg)==96
    assert sum(read('confirm')[k]['checks'] for k in ['refit','linear'])==705
    print('Export reconciliation: passed')
if __name__=='__main__':main()
