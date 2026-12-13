"""Independent, standard-library replay of publication counts from the event ledger."""
import argparse
import csv
from collections import defaultdict
from math import isclose
from pathlib import Path
from statistics import median

HERE=Path(__file__).resolve().parent


def read(source,name):
    with (source/(name+'.csv')).open(encoding='utf8',newline='') as f:
        return list(csv.DictReader(f))


def validate(source):
    if not __debug__:raise RuntimeError('Use Python without -O')
    expected={('cortex','linear'):(931,873,1381,1067,22,22,20),
              ('cortex','logratio'):(990,979,1495,1177,27,27,27),
              ('blood','linear'):(341,254,427,355,6,5,6),
              ('blood','refit'):(341,259,443,343,7,7,7)}
    key=lambda r:(r['cohort'],r['path'])
    group=defaultdict(list)
    for z in read(source,'events'):group[key(z)].append(z)
    paths=read(source,'paths')
    returns=read(source,'returns')
    assert len(paths)==4 and set(map(key,paths))==set(expected)==set(group)
    assert len(returns)==62
    for row in paths:
        series=group[key(row)]
        # Odd parity within a grid cell, not the number of brackets in that cell.
        grids=[set() for _ in range(100)]
        selected={}
        before=2752 if row['cohort']=='cortex' else 758
        prev,prev_right=set(),0
        moves=0
        pairs=[]
        for i,e in enumerate(series,1):
            a,b=float(e['left']),float(e['right'])
            assert 0<=prev_right<a<b<=1 and b-a<=4.e-9
            j=int(100*a)
            assert j==int(100*b) and j/100<a
            assert int(e['event'])==i and int(e['before'])==before
            team=set(e['members'].split(';'))
            delta=int(e['after'])-before
            assert e['trigger'] in team and len(team)==abs(delta)==int(e['size'])
            for g in team:
                assert selected.get(g,delta<0)==(delta<0)
                selected[g]=(delta>0)
            grids[j]^=team
            if prev==team:
                assert delta<0
                pairs.append((i-1,int(100*prev_right)==j))
            before+=delta
            moves+=len(team)
            prev,prev_right=team,b
        assert before==(2031 if row['cohort']=='cortex' else 1043)
        assert set.union(*grids)==set(selected)
        trips=[r for r in returns if key(r)==key(row)]
        assert len(pairs)==len(trips)
        for (n,missed),r in zip(pairs,trips):
            a,b=series[n-1:n+1]
            assert int(r['entry'])==n and int(r['exit'])==n+1 and int(r['missed101'])==missed
            assert r['members']==a['members'] and int(r['size'])==int(a['size'])
            assert a['trigger']==r['trigger_in'] and b['trigger']==r['trigger_out']!=r['trigger_in']
            assert isclose(float(r['min_width']),float(b['left'])-float(a['right']),abs_tol=1e-14)
            assert isclose(float(r['max_width']),float(b['right'])-float(a['left']),abs_tol=1e-14)
            assert int(r['local_monotone'])==1
            sign=dict(z.split(':') for z in r['directions'].split(';'))
            assert set(sign)==set(r['members'].split(';'))
            assert sign[a['trigger']] in ['falling','decreasing']
            assert sign[b['trigger']] in ['rising','increasing']
        counts=(len(selected),len(series),moves,sum(map(len,grids)),len(pairs),
                sum(missed for _,missed in pairs),sum(int(t['cell_monotone']) for t in trips))
        assert counts==expected[key(row)]==tuple(int(row[n]) for n in
            ['switching','locations','moves','grid101','returns','missed_roundtrips','wider_monotone'])
        assert int(row['extremes'])==4*len(series) and int(row['missed'])==moves-counts[3]
        if key(row)==('cortex','linear'):assert sum(int(r['size'])*2 for r in trips)==146
        print(key(row),counts)
    controls=read(source,'controls')
    assert len(controls)==10 and len({(r['design'],r['path']) for r in controls})==10
    for r in controls:
        assert r['unique']==r['matched'] and r['tied']==r['unresolved'] and int(r['extra'])==0
    assert [sum(int(r[k]) for r in controls) for k in ('known','unique','tied')]==[16,14,2]
    times=read(source,'timing')
    assert len(times)==2
    for r in times:
        assert median(float(r['grid'+str(i)]) for i in (1,2,3))==float(r['median'])
        assert int(r['final_stable'])==16161-expected['cortex',r['path']][0]
        assert int(r['initial_stable'])+int(r['initial_unresolved'])==int(r['final_stable'])
    fits=read(source,'example')
    assert len(fits)==155
    marks={}
    for r in fits:
        c=.05*2759/16161
        assert isclose(float(r['critical']),c,abs_tol=1e-16)
        passed=all(float(r[k])<=c for k in ('p3735','p64145','p7171'))
        assert passed==bool(int(r['selected'])) and int(r['rank'])==2756+3*passed
        if r['mark']:marks[r['mark']]=r
    for i,k,g in [(31,'entry','p3735'),(32,'exit','p64145')]:
        e=group['cortex','linear'][i]
        for pos,edge in [('L','left'),('R','right')]:
            r=marks[k+' '+pos]
            assert float(r['t'])==float(e[edge]) and float(r['p7171'])<c
            assert (float(r[g])<=c)==bool(int(r['selected']))
    print('PASS: event order, gene identities, 101-point counts, returns, controls, timings and plot inputs.')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--source',type=Path,default=HERE.parents[1]/'figure_inputs')
    if not ap.parse_args().source.is_dir():
        ap.error('Supply --source EVENT_OUTPUT/source or the figure_inputs directory in Supplementary File 3.')
    validate(ap.parse_args().source)

