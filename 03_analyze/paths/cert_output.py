import gzip
import json
import csv
from core import np, write

def save_certificate(OUT,model,tr,yes,no,leaves,diagnostics):
    sets=np.select([yes,no,tr.flips()],["always_selected","never_selected","witnessed"],default="unresolved")
    with gzip.open(OUT/"gene_classes.csv.gz","wt",newline="",encoding="utf8") as f:
        u=csv.writer(f);u.writerow(["gene","class","endpoint_A","endpoint_B","selected_t","unselected_t"])
        u.writerows((g,k,int(a),int(b),y if np.isfinite(y) else "",n if np.isfinite(n) else "")
                    for g,k,a,b,y,n in zip(model.genes,sets,tr.baseline,tr.end,tr.yes,tr.no))
    write(OUT/"leaves.csv",[dict(left=a,right=b) for a,b,*_ in leaves])
    np.stack([x[2] for x in leaves]).tofile(OUT/"local_must.bits")
    np.stack([x[3] for x in leaves]).tofile(OUT/"local_possible.bits")
    np.stack([x[4] for x in leaves]).astype("<f8").tofile(OUT/"probe_low.bin")
    np.stack([x[5] for x in leaves]).astype("<f8").tofile(OUT/"probe_high.bin")
    write(OUT/"probes.csv",[dict(gene=model.genes[i],index_r=int(i+1)) for i in model.probes])
    write(OUT/"continuous_fit_times.csv",[dict(t=t) for t in sorted(tr.times)])
    (OUT/"diagnostics.json").write_text(json.dumps(diagnostics,indent=2)+"\n")
