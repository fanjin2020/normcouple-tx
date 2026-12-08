from pathlib import Path
import csv,gzip,itertools,sys,tarfile
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"02_preprocess"))

from physical_meta import store

def counts(author,protocol=None):
    if author:
        columns=[]; header=[]; gene=None
        with tarfile.open(D/'GSE64098_RAW.tar','r:') as tar:
            for m in tar.getmembers():
                assert m.isfile() and m.name.endswith('.txt.gz')
                if not m.name.endswith('_'+protocol+'.txt.gz'):continue
                with tar.extractfile(m) as member,gzip.open(member,'rt',newline='') as f:
                    reader=csv.DictReader(f,delimiter='\t'); assert reader.fieldnames==['EntrezID','GeneLength','Count']
                    rows=list(reader)
                current=np.asarray([r['EntrezID'] for r in rows]); assert len(np.unique(current))==len(current)
                if gene is None:gene=current
                else:assert np.array_equal(gene,current)
                columns.append(np.asarray([r['Count'] for r in rows],dtype=int));header.append(m.name.split('_')[0])
        return gene,header,np.column_stack(columns)
    with gzip.open(D/'GSE64098_counts.gz','rt',newline='') as f:
        table=csv.reader(f,delimiter='\t'); header=next(table)[1:]; rec=list(table)
    return np.array([r[0] for r in rec]),header,np.array([r[1:] for r in rec],int)

def run(author=False):
    samples=list(csv.DictReader((PREP/"mixture_samples.csv").open()))
    public=None if author else counts(False);prefix='author_mixture' if author else 'mixture';preds=[]
    for protocol in ("TotalRNA","mRNA"):
        gene,header,mat=counts(True,protocol) if author else public
        assert len(header)==len(set(header)) and set(header)=={r['gsm'] for r in samples if not author or r['library']==protocol} and len(gene)==len(set(gene))
        assert (mat>=0).all() and (mat.sum(axis=0)>0).all()
        Y=mat/mat.sum(axis=0)*1e6
        good=[r for r in samples if r["good"]=="1" and r["library"]==protocol];assert len(good)==15
        for rep in (1,2,3):
            def pure(d):return Y[:,[header.index(r["gsm"]) for r in good if int(r["replicate"])!=rep and int(r["mixture cell line nci-h1975"])==d]].mean(axis=1)
            a,b=pure(0),pure(100);delta=b-a
            order=np.lexsort((gene,delta));marker=np.r_[order[:50],order[-50:]]
            assert delta[marker[:50]].max()<0 and delta[marker[50:]].min()>0
            tests=[r for r in good if int(r["replicate"])==rep and int(r["mixture cell line nci-h1975"]) not in (0,100)]
            assert len(tests)==3
            for r in tests:
                obs=Y[:,header.index(r["gsm"])]
                for rule,mask in [("broad",slice(None)),("restricted",marker)]:
                    g=delta[mask]; resid=(obs-a)[mask];slope=np.clip(g@resid/(g@g),0,1)
                    ls=np.clip(np.linalg.lstsq(g.reshape(-1,1),resid,rcond=None)[0][0],0,1)
                    assert abs(ls-slope)<1e-11
                    preds.append(dict(gsm=r["gsm"],replicate=rep,library=protocol,rule=rule,
                                      estimate=slope,truth=int(r["mixture cell line nci-h1975"])/100))
    store(preds,OUT/(prefix+'_predictions.csv'))
    sums=[]
    for lib,rule in itertools.product(("TotalRNA","mRNA"),("broad","restricted")):
        p=[r for r in preds if (r["library"],r["rule"])==(lib,rule)]
        e=np.array([r["estimate"]-r["truth"] for r in p])
        sums.append(dict(library=lib,rule=rule,preparations=3,heldout_intermediate_libraries=len(p),rmse=np.sqrt(np.mean(e**2)),bias=np.mean(e)))
    store(sums,OUT/(prefix+'_summary.csv'));print(sums)
if __name__=='__main__':
    D,PREP,OUT=map(Path,sys.argv[1:]);run(False);run(True)
