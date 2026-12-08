"""Eligibility and measured mixing fractions from the public GSE64098 matrix metadata."""
from collections import defaultdict
from pathlib import Path
import csv,gzip,sys
def read_meta(acc):
    d=defaultdict(list)
    with gzip.open(D/f"{acc}_meta.gz","rt",encoding="utf-8",newline="") as f:
        for r in csv.reader(f,delimiter="\t"):
            if r and r[0].startswith("!Sample_"):d[r[0][8:]].append(r[1:])
    samples=[]
    for i,k in enumerate(d["geo_accession"][0]):
        a=dict(gsm=k,title=d["title"][0][i],description=d["description"][0][i])
        for rr in d["characteristics_ch1"]:
            key,value=rr[i].split(": ",1);a[key]=value
        samples.append(a)
    assert len({x["gsm"] for x in samples})==len(samples)
    return samples
def store(rows,path):
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
if __name__=="__main__":
    D,OUT=map(Path,sys.argv[1:])
    mix=read_meta("GSE64098")
    for r in mix:
        st,dose,protocol=r["title"].split("_");assert st==r["strain"] and int(dose)==int(r["mixture cell line nci-h1975"])
        assert protocol in ('mRNA','TotalRNA') and int(dose) in (0,25,50,75,100)
        assert int(r['replicate'])==int(st[1]) and st in ('R1','R2','R3','R2D')
        r["library"]=protocol;r["good"]=int(r["description"]=="good quality sample")
        assert bool(r['good'])==(st!='R2D')
    assert len(mix)==40 and len({(r['library'],r['strain'],r['mixture cell line nci-h1975']) for r in mix})==40
    store(mix,OUT/"mixture_samples.csv")
