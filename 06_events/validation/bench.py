"""Independent serial benchmark using the sealed search, no cached tiles. Executed on Linux."""
import sys,os,tempfile,hashlib,json,time,gzip,csv
from pathlib import Path
HERE=Path(__file__).resolve().parent
root=HERE.parent
sys.path[0:0]=[str(root/'cortex'),str(Path(os.environ['NCT_CODE'])/'03_analyze/paths')]
import search as s,core,intervals,logratio
from cert_output import save_certificate
from base import Data,PREP,get,np
def rows(f):
    with gzip.open(f,'rt') as h:return list(csv.DictReader(h))
def go():
    assert __debug__
    for n,h in json.loads((root/'freeze.json').read_text()).items():
        assert hashlib.sha256((root/n).read_bytes()).hexdigest()==h,n
    if hasattr(os,'sched_setaffinity'):
        cores=sorted(os.sched_getaffinity(0))
        os.sched_setaffinity(0,{cores[len(cores)//3]})
    m=core.Model(PREP,'LIBD');out={}
    with tempfile.TemporaryDirectory(dir=HERE) as run:
        run=Path(run)
        for k in ('linear','logratio'):
            r=out[k]={};d=Data(k);full=get(k+'_search')
            d.mask(.5)
            samples=[]
            for _ in range(3):
                start=time.perf_counter()
                masks=np.stack([d.mask(t) for t in np.linspace(0,1,101)])
                samples.append(time.perf_counter()-start)
            r['grid101']=samples;r['grid_genes']=int((masks!=masks[0]).any(0).sum())
            r['grid_moves']=int((masks[1:]!=masks[:-1]).sum())
            assert np.array_equal(masks,np.load(s.TMP/(k+'_masks.npy'))[::2])
            lin=run/'linear';dest=run/k;dest.mkdir()
            start=time.perf_counter()
            if k=='linear':
                tr,yes,no,leaves,diag=intervals.certificate(m)
                save_certificate(dest,m,tr,yes,no,leaves,diag)
            else:logratio.run(m,PREP/'LIBD',lin,dest)
            r['old']=time.perf_counter()-start
            vals=rows(dest/'gene_classes.csv.gz')
            assert vals==rows(s.LINUX/'paths'/k/'gene_classes.csv.gz') or [(v['gene'],v['class']) for v in vals]==[(v['gene'],v['class']) for v in rows(s.LINUX/'paths'/k/'gene_classes.csv.gz')]
            r['old_stable']=sum(v['class'] in ['always_selected','never_selected'] for v in vals)
            r['old_unresolved']=sum(v['class']=='unresolved' for v in vals)
            original=s.TMP
            try:
                s.TMP=dest
                start=time.perf_counter();s.tile.data=d;s.tile.C=s.critical(d);s.tile.stamp=s.mark()
                for i in range(16):s.tile((k,i,16))
                blocks=list(s.iterblocks(k))
                ev=[e for part in blocks for e in part['events']]
                assert not any(b['gaps'] for b in blocks)
                r['event']=time.perf_counter()-start
                assert ev==full['events']
                r['event_count']=len(ev);r['moves']=sum(len(e['genes']) for e in ev)
                r['switching']=len({j for e in ev for j in e['genes']})
                print('SERIAL',k,r,flush=True)
            finally:s.TMP=original
    out['affinity']=sorted(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else []
    out['instrument']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (HERE/'reports'/'benchmark.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':go()

