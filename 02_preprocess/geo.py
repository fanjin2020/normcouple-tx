import csv, gzip, hashlib, re
from collections import Counter, defaultdict

CELL = ("B-cells", "CD4", "CD8", "NK", "Monocytes", "Neutrophils")
FILES = {
    "bulk_counts":"GSE112087_counts-matrix-EnsembIDs-GRCh37.p10.txt.gz",
    "bulk_meta":"GSE112087_series_matrix.txt.gz",
    "ref_counts":"GSE60424_GEOSubmit_FC1to11_normalized_counts.txt.gz",
    "ref_meta":"GSE60424_series_matrix.txt.gz",
}


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(p):
    with p.open("rb") as s:
        return hashlib.file_digest(s,"sha256").hexdigest()


def dump(path, rows):
    it = iter(rows); first = next(it)
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(first),lineterminator="\n")
        w.writeheader();w.writerow(first);w.writerows(it)


def read_meta(p):
    common={}; feats=[]
    with gzip.open(p,"rt",encoding="utf-8-sig",newline="") as f:
        for row in csv.reader(f,delimiter="\t"):
            if not row: continue
            if row[0] in ("!Sample_title","!Sample_geo_accession","!Sample_source_name_ch1"):
                need(row[0] not in common,"Duplicate GEO metadata header")
                common[row[0]]=row[1:]
            if row[0]=="!Sample_characteristics_ch1": feats.append(row[1:])
    ids=common["!Sample_geo_accession"]
    need(len(set(ids))==len(ids) and all(len(a)==len(ids) for a in [*common.values(),*feats]),"GEO columns differ")
    result=[]
    for j,i in enumerate(ids):
        r=dict(gsm=i,title=common["!Sample_title"][j],source=common["!Sample_source_name_ch1"][j])
        for line in feats:
            name,sep,val=line[j].partition(":")
            if sep:
                key=name.strip().lower()
                need(key not in r,"Duplicate metadata: "+key)
                r[key]=val.strip()
        result.append(r)
    return result


def prepare_meta(src, out, reference_only=False):
    d=[]
    if not reference_only:
        bulk=read_meta(src/FILES["bulk_meta"]); lanes=[];donors=defaultdict(list)
        for r in bulk:
            title=r["title"].split()
            lane=title[-1]; parts=lane.rsplit("_",3)
            need(len(title)==2 and len(parts)==4 and re.fullmatch(r"L\d{3}",parts[-1]) and
                 r["tissue"]=="blood" and r["source"]=="RNA from lysed whole blood cells" and
                 r["phenotype"] in ("SLE","Healthy") and r["gender"] in ("F","M") and
                 18<=int(r["age"])<=120, "Unexpected target metadata")
            donor=r["donor"]
            s=dict(sample_id=donor,donor_id=donor,exposure=int(r["phenotype"]=="SLE"),
                   cov_age=int(r["age"]),cov_sex_male=int(r["gender"]=="M"),flowcell=parts[1],
                   library=lane.rsplit("_",1)[0],ancestry=r["ancestry"])
            donors[donor].append(s)
            lanes.append(dict(lane=lane,gsm=r["gsm"],donor_id=donor,flowcell=parts[1]))
        need(len(lanes)==len(set(r["lane"] for r in lanes))==120 and len(donors)==60,"Expected 120 lanes from 60 donors")
        need(all(len(v)==2 and v[0]==v[1] for v in donors.values()),"Lanes differ in library, donor, or phenotype")
        d=[v[0] for k,v in sorted(donors.items())]
        counts=Counter((r["flowcell"],r["exposure"]) for r in d)
        need(counts=={("C8078ANXX",0):29,("C8078ANXX",1):19,("C7JK7ANXX",1):12},"Unexpected batch overlap")
    ref=read_meta(src/FILES["ref_meta"])
    healthy=[dict(library=r["title"],gsm=r["gsm"],donor=r["donorid"],cell=r["celltype"])
             for r in ref if r["diseasestatus"]=="Healthy Control" and r["celltype"] in CELL]
    ids={r["donor"] for r in healthy}
    need(len(ids)==4 and len(healthy)==len({(r["donor"],r["cell"]) for r in healthy})==24 and
         set(r["cell"] for r in healthy)==set(CELL),"Expected four independent healthy reference donors x six classes")
    dump(out/"reference_libraries.csv",healthy)
    if not reference_only:
        dump(out/"target_lanes.csv",lanes);dump(out/"cohort.csv",d)
    return d
