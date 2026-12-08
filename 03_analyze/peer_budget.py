import csv,gzip,sys
from pathlib import Path
import numpy as np
from peer import Family

def run(d):
    with gzip.open(d/"decisions.csv.gz","rt",newline="") as f: rr=list(csv.DictReader(f))
    family=Family(*[np.array([float(r[k]) for r in rr]) for k in ("p0","p1")])
    by_move={"gain":[],"loss":[]}
    with (d/"peer_witnesses.csv").open("w",newline="",encoding="utf8") as f:
        w=csv.writer(f);w.writerow(["gene","direction","minimum_peers","witness_gene_ids"])
        for i,r in enumerate(rr):
            if r["direction"]=="same":continue
            select=r["direction"]=="gain"; chosen=family.witness(i,select)
            if bool(chosen)!=((float(r["p1"])<=float(r["gate0"]))!=select):
                raise ArithmeticError("Witness and conditional cutoff disagree")
            by_move[r["direction"]].append(len(chosen))
            w.writerow([r["gene"],r["direction"],len(chosen),";".join(rr[k]["gene"] for k in sorted(chosen))])
    with (d/"peer_summary.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow("direction changes positive median_positive max_positive within_10 within_100 median_fraction_family".split())
        for move,counts in by_move.items():
            pos=np.array([i for i in counts if i]);mid=float(np.median(pos)) if len(pos) else None
            w.writerow([move,len(counts),len(pos),mid,int(max(pos)) if len(pos) else None,int((pos<=10).sum()),int((pos<=100).sum()),mid/len(rr) if len(pos) else None])
if __name__=="__main__":run(Path(sys.argv[1]))
