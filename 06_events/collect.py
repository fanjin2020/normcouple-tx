"""Make publication tables from the full-family scan and independent controls."""
import argparse
import csv
import json
import os
from pathlib import Path
from statistics import median
import sys

HERE = Path(__file__).resolve().parent
PATHS = [('cortex','linear'), ('cortex','logratio'), ('blood','linear'), ('blood','refit')]


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def save(out, name, rows):
    with (out/(name+'.csv')).open('w', encoding='utf8', newline='') as f:
        w = csv.DictWriter(f, list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def load(d, name):
    return json.loads((d/(name+'.json')).read_text(encoding='utf8'))


def compile_path(d, reports, cohort, path):
    brain = cohort == 'cortex'
    name = cohort+'_'+path
    if brain:
        data = load(d, path+'_search')
        assert not data['gaps']
    else:
        # The tight floating-point search alone leaves gaps; use the Arb-confirmed intervals.
        data = {'events':[dict(left=float(s['t_left']),right=float(s['t_right']),
            old=int(s['old']),new=int(s['new']),trigger=s['trigger'],genes=s['members'].split(';'))
            for s in read(d/(path+'_isolated.csv'))]}
    original = read(d/(path+'_events.csv'))
    assert len(data['events']) == len(original)
    ids, lookup, seen = set(), {}, set()
    ledger, trips = [], []
    # Reconcile the fine brackets with the independently labelled event order.
    for i, (row, e) in enumerate(zip(original, data['events']), 1):
        a,b = e['left'],e['right']
        old,new = e['old'],e['new']
        assert float(row['left']) <= a < b <= float(row['right'])
        assert (int(row['event']),int(row['old']),int(row['new'])) == (i,old,new)
        m = row['members'].split(';')
        if not brain: assert set(e['genes'])==set(m) and row['trigger']==e['trigger']
        assert abs(old-new) == len(m) == len(set(m)) == len(e['genes'])
        assert row['trigger'] in m and e['trigger'] in e['genes']
        assert lookup.setdefault(e['trigger'],row['trigger']) == row['trigger']
        if i > 1:
            assert ledger[-1]['right'] < a and ledger[-1]['after'] == old
        for g in m:
            if g in seen:
                assert (g in ids) == (new < old)
            if new > old: ids.add(g)
            else: ids.discard(g)
            seen.add(g)
        ledger.append(dict(cohort=cohort,path=path,event=i,left=a,right=b,before=old,after=new,
                           size=len(m),trigger=row['trigger'],members=row['members']))
    stats = load(reports, name+'_peers')
    grid = load(reports, name+'_timing')['101']
    assert stats['events'] == len(ledger) and stats['extremes'] == 4*len(ledger)
    assert len(seen) == grid['genes']
    directions = read(d/(path+('_member_directions.csv' if brain else '_monotonicity.csv')))
    source = read(d/(path+('_roundtrips.csv' if brain else '_returns.csv')))
    # Equality of changes as sets, not just equality of the flanking list sizes.
    for l,r in zip(ledger,ledger[1:]):
        if l['before'] != r['after'] or set(l['members'].split(';')) != set(r['members'].split(';')):
            continue
        idx = l['event']
        orig = source[len(trips)]
        assert l['after'] > l['before'] and int(orig['first']) == idx
        assert l['trigger'] != r['trigger'] and l['size'] >= 2
        signs = [z for z in directions if int(z['first'])==idx]
        assert {z['gene'] for z in signs} == set(l['members'].split(';'))
        ok = ('increasing','decreasing','rising','falling')
        assert all(z['p_direction'] in ok for z in signs)
        cell = all(z['cell_direction' if brain else 'cell_p_direction'] in ok for z in signs)
        assert not any(l['left'] <= k/100 <= l['right'] or r['left'] <= k/100 <= r['right'] for k in range(101))
        missed = not any(l['right'] < k/100 < r['left'] for k in range(101))
        assert int(orig['miss101']) == int(missed)
        trips.append(dict(cohort=cohort,path=path,entry=idx,exit=idx+1,
                          trigger_in=l['trigger'],trigger_out=r['trigger'],size=l['size'],
                          min_width=r['left']-l['right'],max_width=r['right']-l['left'],
                          missed101=int(missed),local_monotone=1,cell_monotone=int(cell),
                          members=l['members'],directions=';'.join(z['gene']+':'+z['p_direction'] for z in signs)))
    assert len(trips)==len(source)
    moves = sum(z['size'] for z in ledger)
    summary = dict(cohort=cohort,path=path,family=stats['members'],switching=len(seen),
                   locations=len(ledger),moves=moves,grid101=grid['moves'],missed=moves-grid['moves'],
                   returns=len(trips),missed_roundtrips=sum(z['missed101'] for z in trips),
                   wider_monotone=sum(z['cell_monotone'] for z in trips),extremes=stats['extremes'])
    return summary,ledger,trips


def controls(reports):
    for case in ('needle','wide','solo','disjoint','tie'):
        for path in ('linear','logratio'):
            d = load(reports, case+'_'+path)
            simple = [z for z in d['truth'] if len(z['drivers'])==1]
            ties = [z for z in d['truth'] if len(z['drivers'])>1]
            assert len(simple)==len(d['solver']) and len(ties)==len(d['unresolved'])
            for z,r in zip(simple,d['solver']):
                assert r['left']<=z['t']<=r['right'] and z['direction']==r['direction']
                assert z['drivers']==[r['trigger']] and set(d['team'])==set(r['genes'])
            for z,(a,b) in zip(ties,d['unresolved']):
                assert a<=z['t']<=b
            yield dict(design=case,path=path,known=len(d['truth']),unique=len(simple),
                       matched=len(d['solver']),tied=len(ties),unresolved=len(d['unresolved']),
                       grid101=d['grid']['101']['events'],extra=0)


def example(trips,ledger):
    sys.path.insert(0,str(HERE/'cortex'))
    from base import Data, prob, bh_score, M, np
    d = Data('linear')
    ex = next(z for z in trips if z['size']>=3 and z['cohort']=='cortex' and z['path']=='linear')
    j = ex['entry']-1
    a,b = ledger[j:j+2]
    assert a['event']==32 and a['members']=='3735;64145;7171'
    genes = a['members'].split(';')
    ix = np.array([d.index[k] for k in genes])
    c = .05*a['after']/M
    left = max(.03330,(ledger[j-1]['right']+a['left'])/2)
    right = (b['right']+ledger[j+2]['left'])/2
    knots = [z[k] for z in (a,b) for k in ('left','right')]
    for t in sorted(set(np.linspace(left,right,151).tolist()+knots)):
        stat = d.stat(t)
        sel = bh_score(stat,d.crit)
        p = prob(stat[ix])
        high = a['right']<=t<=b['left']
        assert int(sel.sum())==a['after' if high else 'before'] and (sel[ix]==high).all()
        yield dict(t=t,rank=int(sel.sum()),critical=c,p3735=p[0],p64145=p[1],p7171=p[2],
                   selected=int(high),mark={knots[0]:'entry L',knots[1]:'entry R',
                                            knots[2]:'exit L',knots[3]:'exit R'}.get(t,''))


def build(cortex,blood,reports,out):
    out.mkdir(exist_ok=True,parents=True)
    summaries,events,returns,times = [],[],[],[]
    for cohort,path in PATHS:
        summary,ledger,trips=compile_path(cortex if cohort=='cortex' else blood,reports,cohort,path)
        summaries.append(summary)
        events.extend(ledger)
        returns.extend(trips)
    save(out,'paths',summaries)
    save(out,'events',events)
    save(out,'returns',returns)
    save(out,'controls',list(controls(reports)))
    for path in ('linear','logratio'):
        bench=load(reports,'benchmark')[path]
        z=next(s for s in summaries if s['cohort']=='cortex' and s['path']==path)
        assert (bench['switching'],bench['grid_genes'],bench['grid_moves'],bench['event_count'],bench['moves']) == (
                z['switching'],z['switching'],z['grid101'],z['locations'],z['moves'])
        times.append(dict(path=path,grid1=bench['grid101'][0],grid2=bench['grid101'][1],
                    grid3=bench['grid101'][2],median=median(bench['grid101']),bounds=bench['old'],
                    scan=bench['event'],initial_stable=bench['old_stable'],initial_unresolved=bench['old_unresolved'],
                    final_stable=z['family']-z['switching'],final_unresolved=0))
    save(out,'timing',times)
    save(out,'example',list(example(returns,events)))
    print('Validated',len(events),'locations and',len(returns),'complete returns.')


if __name__=='__main__':
    if not __debug__: raise SystemExit('Run without -O.')
    ap=argparse.ArgumentParser()
    for k in ('cortex','blood','reports','out','work'):
        ap.add_argument('--'+k,type=Path,required=True)
    a=ap.parse_args()
    os.environ['NCT_WORK']=str(a.work.resolve())
    os.environ['NCT_CODE']=str(HERE.parent)
    build(a.cortex,a.blood,a.reports,a.out)

