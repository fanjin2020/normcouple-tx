import argparse, time
from pathlib import Path
import core, intervals, logratio
from cert_output import save_certificate
import numpy as np

def run(src, ref, out):
    model=core.Model(src,ref)
    def frac(n):return np.array([[float(v) for v in list(r.values())[1:]] for r in core.read(src/ref/(n+".csv"))])
    curve=logratio.Curve(frac("A"),frac("B"));C=model.D[:,:model.nc]; rec=[]
    sets={}
    for path in ("linear","logratio"):
        hits=[]
        for i in range(201):
            t=i/200
            s=model.statistic(t) if path=="linear" else logratio.actual(model,curve,C,t)
            hits.append(core.step(s,model.crit))
        calls=np.array(hits)
        np.packbits(calls,axis=1,bitorder="little").tofile(out/(path+"_grid201.bits"))
        for k in (2,5,21,101,201):
            h=calls[::200//(k-1)]; flip=h.any(0)&~h.all(0); eq=h[0]==h[-1]
            if k in (101,201):
                sets[path,k]={"switch":flip,"entry":eq&flip&~h[0],"exit":eq&flip&h[0]}
            rec.append(dict(path=path,points=k,donors=model.D.shape[0],family=len(model.genes),baseline=int(h[0].sum()),end=int(h[-1].sum()),
                       witnessed=int(flip.sum()),hidden_entries=int((eq&flip&~h[0]).sum()),hidden_exits=int((eq&flip&h[0]).sum())))
    core.write(out/"grid.csv",rec)
    compare=[]
    for (left,n),(right,m) in [(("linear",101),("logratio",101)),(("linear",101),("linear",201)),(("logratio",101),("logratio",201)),(("linear",201),("logratio",201))]:
        for kind,a in sets[left,n].items():
            b=sets[right,m][kind];u=int((a|b).sum());i=int((a&b).sum())
            compare.append(dict(path_a=left+str(n),path_b=right+str(m),set=kind,n_a=int(a.sum()),n_b=int(b.sum()),overlap=i,a_only=int((a&~b).sum()),b_only=int((b&~a).sum()),union=u,jaccard=i/u if u else 1.0))
    core.write(out/"geometry_overlap.csv",compare)
    if ref=="LIBD":
        records=[]
        for k in (2,5,21,101):
            start=time.perf_counter();tr=core.observed_grid(model,k);nf=int(tr.flips().sum())
            records.append(dict(method=k,witnessed=nf,confirmed_stable=0,unresolved=len(model.genes)-nf,seconds=time.perf_counter()-start))
        lin=out/"linear";lin.mkdir(exist_ok=True);start=time.perf_counter()
        t,y,n,leaves,diag=intervals.certificate(model);save_certificate(lin,model,t,y,n,leaves,diag)
        nf=int(t.flips().sum());ns=int(y.sum()+n.sum())
        records.append(dict(method="continuous",witnessed=nf,confirmed_stable=ns,unresolved=len(model.genes)-nf-ns,seconds=time.perf_counter()-start))
        core.write(out/"comparison.csv",records)
        geo=out/"logratio";geo.mkdir(exist_ok=True)
        logratio.run(model,src/ref,lin,geo)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("input",type=Path);p.add_argument("ref",choices=["LIBD","SEAAD"]);p.add_argument("output",type=Path)
    a=p.parse_args();a.output.mkdir(exist_ok=True,parents=True);run(a.input,a.ref,a.output)
