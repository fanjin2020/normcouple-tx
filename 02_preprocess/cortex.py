"""Derive subjects, test family and fixed response from GEO counts, not from gene results."""
import csv, gzip, io, json, re, subprocess, tarfile
from pathlib import Path
import numpy as np

GROUP={"Alzheimer's disease":1,"Alzheimer disease":1,"Control":0,"control":0,"Neurologically normal":0,"neurologically normal":0}


def write(p, head, rows):
    with p.open("w",encoding="utf8",newline="") as f:
        w=csv.writer(f,lineterminator="\n");w.writerow(head);w.writerows(rows)


def require(condition, message):
    if not condition: raise ValueError(message)


def cohort(path):
    meta=[]
    with gzip.open(path,"rt",encoding="utf8") as f:
        for s in f:
            if s.startswith("^SAMPLE = "):
                meta.append({"sample_id":s.strip().split(" = ")[1]})
            elif meta and s.startswith("!Sample_characteristics_ch1 = "):
                k,v=s.rstrip().split(" = ",1)[1].split(":",1);k=k.strip().lower().replace(" ","_").replace(".","_")
                require(k not in meta[-1],"Duplicate characteristic "+k);meta[-1][k]=v.strip()
    require(len(meta)==len({r["case_id"] for r in meta})==len({r["sample_id"] for r in meta})==289,"Unexpected GEO donor axis")
    out=[]
    for r in meta:
        exposure=GROUP[r["diagnosis"]]
        try: age=float(r["age"])
        except ValueError:continue
        if 18<=age<=120 and r["sex"] in ("M","F") and r["tissue"].lower()=="fusiform gyrus":
            out.append((r["sample_id"],r["case_id"],exposure,age,int(r["sex"]=="M")))
    require(len(out)==288 and sum(r[2] for r in out)==218,"Unexpected complete-case cohort")
    return out


def counts(raw, samples):
    names=[r[0] for r in samples]; axis=None
    with tarfile.open(raw,"r:") as tar:
        members={m.name.split("_")[0]:m for m in tar.getmembers()}
        require(len(members)==len(tar.getmembers())==289,"Unexpected count archive")
        for i,k in enumerate(names):
            m=members[k]; require(m.isfile() and re.fullmatch(r"GSM\d+_sample\d+\.tsv\.gz",m.name),"Invalid count filename")
            with tar.extractfile(m) as f,gzip.GzipFile(fileobj=f) as g,io.TextIOWrapper(g) as inp:
                h=[next(inp).rstrip() for _ in range(4)]
                require("#count=Number of reads uniquely aligning to gene model" in h and h[-1]=="ID_REF\tVALUE\tcount","Unexpected count columns")
                v=list(csv.reader(inp,delimiter="\t")); ids=[r[0] for r in v]; n=np.array([int(r[2]) for r in v],dtype=np.int64)
                if axis is None:
                    axis=ids;require(len(set(ids))==len(ids)==30727,"Invalid count gene axis")
                    matrix=np.empty((len(ids),len(names)),dtype=np.int32)
                require(axis==ids and min(n)>=0 and max(n)<2**31 and sum(n)>0,"Invalid read counts or gene order")
                matrix[:,i]=n
    return np.asarray(axis),matrix


def prepare(raw, out, rscript, generate_signatures):
    samples=cohort(raw/"GSE125583_family.soft.gz"); ids,Y=counts(raw/"GSE125583_RAW.tar",samples)
    with (raw/"clinical_marker_mapping.csv").open() as f: panel=list(csv.DictReader(f))
    with gzip.open(raw/"gene_id_mapping_snapshot.csv.gz","rt") as f: mapping=list(csv.DictReader(f))
    marks={v["ensembl"] for v in panel}
    excluded={v["entrez"] for v in mapping if v["ensembl"] in marks}
    excluded.update(v["entrez"] for v in panel if v["included"]=="True")
    lib=Y.sum(axis=0,dtype=np.int64)
    select=(np.sum(Y/lib*1e6>=1,axis=1)>=144)&~np.isin(ids,list(excluded))
    idx=np.flatnonzero(select); idx=idx[np.argsort(ids[idx],kind="stable")]
    require(len(idx)==16161,"CPM and reference-marker filters did not reproduce the 16,161-gene family")
    out.mkdir(parents=True,exist_ok=True)
    write(out/"samples.csv",["sample_id","subject","exposure","age","male"],samples)
    write(out/"background.csv",["gene"],((i,) for i in ids)); write(out/"genes.csv",["gene"],((i,) for i in ids[idx]))
    Y.astype("<i4").T.tofile(out/"counts.bin")
    signatures=out/"signatures";generate_signatures(signatures)
    require(signatures.is_dir(),"Rebuild the reference banks and marker signatures first")
    subprocess.run([rscript,"--vanilla",str(Path(__file__).with_name("cortex.R")),str(raw),str(out),str(signatures)],check=True)
    den=np.loadtxt(out/"tmm.txt")
    require(den.shape==(288,) and np.all(np.isfinite(den)&(den>0)),"Invalid TMM library")
    np.log2(1+Y[idx].T/den[:,None]*1e6).astype("<f8").tofile(out/"y.bin")
    (out/"input_mode.json").write_text(json.dumps({"fractions":"computed-from-reference-banks","raw_counts":True,"family_from_count_filter":True})+"\n")
