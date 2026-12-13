"""Separate envelope audit; time grids in actual model dimensions using fresh fits."""
from pathlib import Path
import sys,csv,json,time
here=Path(__file__).resolve().parent
base=here.parent
cortex=base/'cortex'
blood=base/'blood'
def setup(cohort,kind):
    if cohort=='cortex':
        sys.path.insert(0,str(cortex))
        from recheck import Point,Data,read,get
        sv=Point(kind)
        d=Data(kind)
        events=get(kind+'_search')['events']
        return d.mask,sv.score,sv.select,[(r['left'],r['right'],r['trigger'],r['old'],r['new'],r['genes']) for r in events],d.genes
    sys.path.insert(0,str(blood))
    from audit import Data,select
    d=Data(kind);idx={g:i for i,g in enumerate(d.genes)}
    with (blood/'outputs'/(kind+'_isolated.csv')).open() as f:
        events=[(float(r['t_left']),float(r['t_right']),idx[r['trigger']],int(r['old']),int(r['new']),
                 sorted(idx[x] for x in r['members'].split(';'))) for r in csv.DictReader(f)]
    return lambda t:select(d.p(t)),d.p,select,events,d.genes
def main(cohort,kind,task):
    mask,score,select,records,genes=setup(cohort,kind)
    import numpy as np
    report={}
    if task=='peers':
        start=time.perf_counter()
        checks=0
        for j,(x,y,trig,n,m,team) in enumerate(records):
            l,r=score(x),score(y);a,b=select(l),select(r)
            assert a.sum()==n and b.sum()==m and np.flatnonzero(a!=b).tolist()==team
            # Both extrema include ALL nontrigger coordinates. Monotonicity sandwiches every mixed subset.
            for edge in (np.minimum(l,r),np.maximum(l,r)):
                for values,truth in [(l,a),(r,b)]:
                    edge[trig]=values[trig]
                    assert np.array_equal(select(edge),truth),(cohort,kind,j,trig)
                    checks+=1
        report=dict(events=len(records),members=len(genes),extremes=checks,seconds=time.perf_counter()-start)
    elif task=='timing':
        mask(.5)
        for n in [2,5,21,41,101,201]:
            runs=[]
            for rep in range(3):
                start=time.perf_counter()
                g=np.stack([mask(i/(n-1)) for i in range(n)])
                runs.append(time.perf_counter()-start)
                if rep:assert np.array_equal(g,ref)
                ref=g
            p=g[0].copy();j=0
            for step in range(1,n):
                t=step/(n-1)
                while j<len(records) and records[j][1]<t:
                    p[records[j][-1]]^=True
                    j+=1
                assert j==len(records) or records[j][0]>t
                assert np.array_equal(p,g[step])
            assert j==len(records)
            report[n]=dict(median=float(np.median(runs)),replicates=runs,
                           genes=int((g!=g[0]).any(0).sum()),moves=int((g[1:]!=g[:-1]).sum()))
    else:raise KeyError(task)
    dest=here/'reports';dest.mkdir(exist_ok=True)
    tag='_'.join((cohort,kind,task));print(tag,report,flush=True)
    (dest/(tag+'.json')).write_text(json.dumps(report,indent=2))
if __name__=='__main__':
    assert __debug__
    main(*sys.argv[1:])

