"""Compute the train-only moments from the seven checksum-verified reference-bank files."""
import argparse, csv, gzip, hashlib, json, sys, tempfile
import numpy as np
from pathlib import Path

def main(up,banks,work,raw,axis):
    spec=json.loads((up/"publication/input_definitions/computational_specification.json").read_bytes())
    for name,expected in spec["input_sha256"].items():
        if name.startswith("external/"):continue
        file=banks/("gene_identity_map.csv" if name=="gene_map" else name)
        with file.open("rb") as f:
            if hashlib.file_digest(f,"sha256").hexdigest()!=expected:raise ValueError(f"Incorrect reference bank {file}")
    sys.path.insert(0,str(up))
    from pipeline.cross_method import _setup_runtime
    work.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as temp:
        c,_,_=_setup_runtime(Path(temp))
        write_signatures(c,banks,raw,work,axis)

def write_signatures(c,banks,raw,work,axis):
    _,jobs=c.full_inputs({k:banks/k for k in ("LIBD","SEAAD")},banks/"gene_identity_map.csv")
    with (raw/"clinical_marker_mapping.csv").open() as f:axes=list(csv.DictReader(f))
    with axis.open() as f:test={r["gene"] for r in csv.DictReader(f)}
    with gzip.open(raw/"gene_id_mapping_snapshot.csv.gz","rt") as f:
        ensembl={r["ensembl"] for r in csv.DictReader(f) if r["entrez"] in test}
    for job in jobs:
        ref=job["source"]["label"]; base=c.M.reference(job["source"],job["refs"])
        inds=job["panels"]["balanced"]; mapping={r["ensembl"]:r for r in axes if r["reference"]==ref}
        keys=job["source"]["genes"][inds]; owners=c.E.official_markers(job).cell_type.to_numpy(int)
        take=[i for i,k in enumerate(keys) if mapping[k]["included"]=="True"]
        assert len(keys)==300 and all(int(mapping[k]["cell_type"])==v for k,v in zip(keys,owners))
        P=base["A"][inds[take]]; totals=base["counts"][inds[take]].sum(0); anchor=totals.sum()/sum(totals/P.sum(0))
        non_test=1-base["counts"][np.isin(job["source"]["genes"],list(ensembl))].sum()/sum(totals/P.sum(0))
        if not 0<non_test<=1:raise ValueError("Invalid reference non-test count share")
        with (work/(ref+"_signature.csv")).open("w",newline="") as f:
            w=csv.writer(f);w.writerow(["entrez","owner",*c.M.CT]);w.writerows((mapping[keys[i]]["entrez"],owners[i],*row) for i,row in zip(take,P,strict=True))
        with (work/(ref+"_scale.csv")).open("w",newline="") as f:
            w=csv.writer(f);w.writerow(["cell","yield","anchor","non_test_share"]);w.writerows((cl,y,anchor,non_test) for cl,y in zip(c.M.CT,base["pooled_yield"],strict=True))

if __name__=="__main__":
    p=argparse.ArgumentParser();[p.add_argument(n,type=Path) for n in ("upstream","banks","out","raw","axis")]
    a=p.parse_args();main(a.upstream.resolve(),a.banks.resolve(),a.out.resolve(),a.raw.resolve(),a.axis.resolve())
