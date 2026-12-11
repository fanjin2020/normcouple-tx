"""Post-fit integrity checks. Never imported by preprocessing, fitting or plotting."""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/"04_export"));from tables import read

def require(ok,msg):
    if not ok:raise ValueError(msg)

def digest_rows(rows,fields):
    vals=sorted([[str(r[k]) for k in fields] for r in rows])
    return hashlib.sha256(json.dumps(vals,ensure_ascii=True,separators=(",",":")).encode()).hexdigest()

def full_inventory(work):
    sys.path.insert(0,str(ROOT))
    import reproduce as driver
    version=driver.source_version()
    raw={n:driver.digest(work/"raw"/n) for n in driver.CATALOG}
    require(raw=={n:v["sha256"] for n,v in driver.CATALOG.items()},"Raw deposits failed verification")
    for track in driver.TRACKS:
        for stage,parent in [("preprocess","prepared"),("analyze","results"),("export","tables"),("figures","figures")]:
            folder=work/parent/track
            rec=json.loads((folder/".completed.json").read_bytes())
            plan=rec["plan"]
            require(plan["version"]==version and (plan["track"],plan["stage"])==(track,stage),str(folder)+": wrong code/stage")
            require(rec["files"] and rec["files"]==driver.write_tree(folder),str(folder)+": missing or changed outputs")
            if stage=="preprocess":
                tags=set(driver.raw_inputs(track,None))
                for name,item in driver.CATALOG.items():
                    if tags.intersection(item["tracks"]):
                        require(plan["dependencies"].get(name)==raw[name],str(folder)+": missing raw provenance for "+name)
            if stage!="preprocess":
                predecessor=work/("prepared" if stage=="analyze" else "results")/track/".completed.json"
                require(plan["dependencies"]["predecessor"]==driver.digest(predecessor),str(folder)+": wrong predecessor")
            if stage=="analyze" and track in ("cortex","blood"):
                require(plan["with_voom" if track=="cortex" else "with_edger"],track+": missing optional full-run branch")
            if stage=="figures" and track=="cortex":
                require(plan["dependencies"].get("prepared")==driver.digest(work/"prepared/cortex/.completed.json"),"Wrong cortical design for figure geometry")
    for name in [*(f"Figure_{i}" for i in range(1,6)),*(f"Figure_S{i}" for i in range(1,6)),"Graphical_Abstract"]:
        for ext in (".pdf",".png"):
            p=work/"paper_outputs"/(name+ext);require(p.is_file() and p.stat().st_size>0,str(p))
    for name in ("tradeoffs.csv", "endpoint_peer_comparison.csv"):
        require((work/"paper_outputs"/name).is_file(),f"Missing assembled table: {name}")
    for name in ("geometry_donor","mea1_interval_decisions","ascl1_cube","path_membership","first_witness_bins","ascl1_minimum","ascl1_replacements","angle_rings","flow_gene_differences"):
        require((work/"paper_outputs/source_data"/(name+".csv")).is_file(),f"Missing figure source data: {name}")
    dest=work/"paper_outputs";seal=json.loads((dest/".completed.json").read_bytes())
    require(seal["version"]==version and seal["files"]==driver.write_tree(dest),"Assembled figures or numeric table changed")
    require(seal["inputs"]=={f"{kind}/{tr}":driver.digest(work/kind/tr/".completed.json") for tr in ("cortex","blood","mixtures","flow","core") for kind in ("results","figures")},"Wrong source for assembled figures")


def check(work,full=False):
    if full:full_inventory(work)
    d=work/"results"; golden=json.loads(Path(__file__).with_name("regression.json").read_bytes());n=0
    peer_counts = {}
    for tag,key in golden["pairs"].items():
        folder=d/key["folder"];f=folder/"decisions.csv.gz"
        if not f.is_file():
            require(not full,f"Full run is missing endpoint: {f}")
            continue
        r=read(f); w=read(folder/"peer_witnesses.csv")
        changes=[v for v in r if v["direction"]!="same"]
        for pcol,qcol in [("p0","q0"),("p1","q1")]:
            pv=np.asarray([float(v[pcol]) for v in r]);order=np.argsort(pv)
            expected=np.minimum(1,np.minimum.accumulate((pv[order]*len(pv)/np.arange(1,len(pv)+1))[::-1])[::-1])
            q=np.asarray([float(v[qcol]) for v in r]);require(np.allclose(q[order],expected,atol=2e-12,rtol=2e-12),tag+" BH")
        require(digest_rows(changes,golden["decision_fields"])==key["decisions"],tag+" classifications")
        require(digest_rows(w,golden["peer_fields"])==key["peers"],tag+" peer minima")
        local={v["gene"]:v for v in changes}
        for v in w:
            picks=v["witness_gene_ids"].split(";") if v["witness_gene_ids"] else []
            require(v["gene"] in local and v["gene"] not in picks and len(set(picks))==len(picks)==int(v["minimum_peers"]),tag+" witness IDs")
        for direction in ("gain", "loss"):
            counts = [int(v["minimum_peers"]) for v in w if v["direction"] == direction]
            own = counts.count(0)
            peer_counts[key["folder"], direction] = (len(counts), own, len(counts) - own)
        n+=1;print(tag,"BH and all gene-level decision/peer records passed")
    if full:
        peer_counts["pooled", "all"] = tuple(map(sum, zip(*peer_counts.values())))
        report = read(work/"paper_outputs/endpoint_peer_comparison.csv")
        observed = {(r["fitted_pair"], r["direction"]): tuple(int(r[k]) for k in
            ("endpoint_crossings", "focal_p_sufficient", "peer_updates_required")) for r in report}
        require(len(report) == len(peer_counts) and observed == peer_counts, "Focal-p comparison: disagreement with gene-level witnesses")
    if (d/"cortex").exists():
        both=read(d/"cortex/LIBD/paths/logratio/both_paths.csv.gz")
        require(digest_rows(both,golden["joint_fields"])==golden["joint_hash"],"Two-path classifications")
        r=read(d/"cortex/LIBD/paths/logratio/independent_R.csv")[0]
        require(float(r["maximum_probe_violation"])==0 and float(r["max_endpoint_q_error"])<1e-10,"R/Python path check")
        n+=1
    if (d/"blood/count_model").exists():
        z=read(d/"blood/count_model/nb_summary.csv")
        require({r["likelihood"] for r in z}=={"native_p","ind_p"} and len(z)==4,"Count model variants")
        for r in z:require(int(r["alternative"])-int(r["baseline"])==int(r["gains"])-int(r["losses"]),"Count model accounting")
        n+=1
    if (d/"flow").exists():
        r=read(d/"flow/external_genes.csv");iv={v["metric"]:v for v in read(d/"flow/external_intervals.csv")}
        for k,i,j in [("median_RNA_pair","beta_T","beta_M"),("median_TMM_flow","beta_T","beta_F"),("median_MRN_flow","beta_M","beta_F")]:
            m=np.median([abs(float(v[i])-float(v[j])) for v in r]);require(abs(m-float(iv[k]["observed"]))<1e-12,"Flow median: "+k)
        n+=1
    if (d/"public-blood").exists():
        z=read(d/"public-blood/validation_yield.csv");v={r["rule"]:int(r["confirmed"]) for r in z if int(r["k"])==100}
        require(v=={"A":39,"B":39,"C":37},"External candidate audit");n+=1
    if (d/"physical").exists():
        z=read(d/"physical/mixture_independent_check.csv")
        require(len(z)==2 and {v["source"] for v in z}=={"ncbi","submitter"} and
                all(int(v["predictions"])==36 and 0<=float(v["max_abs_delta"])<1e-10 for v in z),
                "Physical mixtures: two complete independent R checks");n+=1
    if (d/"renal").exists():
        z=json.loads((d/"renal/continuous_renal.json").read_bytes());require(len(z)>0 and z[-1]["cohort"]=="renal16","Renal interval audit");n+=1
    if (d/"mixtures").exists():
        import csv,gzip
        from collections import Counter
        m=d/"mixtures"
        for name,draws in (("alignment",20),("exclusion",60)):
            rows=read(m/name/"draws.csv.gz")
            oracle=[r for r in rows if r["method"]=="oracle"]
            keys={(r["donor"],r["direction"],r["draw"]) for r in oracle}
            groups=Counter((donor,direction) for donor,direction,_ in keys)
            require(len(keys)==len(oracle) and len(groups)==24 and set(groups.values())=={draws},name+" donor/direction/draw coverage")
            require(all(float(r["rmse"])==0 and float(r["common_axis_error_norm"])==0 for r in oracle),name+" known-fraction error")
        with gzip.open(m/"alignment/genes.csv.gz","rt",encoding="utf8",newline="") as f:
            count=0
            for r in csv.DictReader(f):
                residual=float(r["delta_beta"])-float(r["composition"])-float(r["noise"])
                crossed=(float(r["q0"])<=0.05)!=(float(r["q1"])<=0.05)
                require(abs(residual)<1e-9 and crossed==(r["crossed"].lower()=="true"),"Mixture shift or BH decision")
                count+=1
            require(count==191_000,"Incomplete gene-level mixture fits: "+str(count))
        print("Mixture design and",count,"gene-level identities and threshold decisions passed")
        n+=1
    if not n:raise ValueError("No supported fit found")
    print("Verified",n,"independent checks or endpoint comparisons.")
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("work",type=Path)
    ap.add_argument("--full",action="store_true",help="Require all eight tracks, full branches, fresh stage receipts and the complete paper figure set")
    a=ap.parse_args();check(a.work,a.full)
