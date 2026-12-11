"""NormCouple-Tx staged reproduction. All writes go under the selected work directory."""
import argparse, hashlib, json, os, subprocess, sys, tempfile
from pathlib import Path

ROOT=Path(__file__).resolve().parent
STAGES=("download","preprocess","analyze","export","figures")
TRACKS=("blood","flow","cortex","mixtures","renal","public-blood","physical","core")
COMMIT="381d49e51fabfbde47e6cb561b3374b5ed990bdf"
R44=os.environ.get("R44","Rscript")
for k in ["OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS","BLIS_NUM_THREADS"]:
    os.environ[k]="1"
os.environ["PYTHONDONTWRITEBYTECODE"]="1"
sys.dont_write_bytecode=True
for f in ("01_download","02_preprocess","04_export"):sys.path.insert(0,str(ROOT/f))
from fetch import fetch, digest, CATALOG


def call(*cmd,cwd=None,site=None):
    env=os.environ.copy()
    if site and os.environ.get(site):env["PYTHONPATH"]=os.environ[site]
    if os.name=="nt":
        for k in ("LANG","LC_ALL","LC_CTYPE"):
            if env.get(k,"").upper() in ("C.UTF-8","C.UTF8"):env.pop(k)
    subprocess.run(list(map(str,cmd)),check=True,cwd=cwd,env=env)


def need(p, why="Run the preceding stage first"):
    if not p.exists():raise FileNotFoundError(f"{why}: {p}")
    return p


def R(exe,name,*args):
    call(exe,"--vanilla",ROOT/"03_analyze"/name,*args,cwd=ROOT/"03_analyze")

def doctor(a,tracks):
    import numpy as np
    if sys.version_info[:3]!=(3,12,14) or np.__version__!="2.3.5":raise RuntimeError("Use Python 3.12.14 with NumPy 2.3.5")
    call(a.rscript,"--vanilla",ROOT/"environment/check.R","audit")
    call(a.plot_python,"-B","-c","import matplotlib,numpy,scipy; assert (matplotlib.__version__,numpy.__version__,scipy.__version__)==('3.10.1','2.2.6','1.15.3')",site="NCT_PLOT_SITE")
    if "blood" in tracks and a.with_edger:
        libs=[v for v in os.environ.get("NCT_EDGER_LIBS","").split(os.pathsep) if v]
        call(os.environ.get("NCT_EDGER_RSCRIPT",a.rscript),"--vanilla",ROOT/"environment/check.R","edger",*libs)
    if "cortex" in tracks and a.with_voom:
        libs=[v for v in os.environ.get("NCT_VOOM_LIBS","").split(os.pathsep) if v]
        call(os.environ.get("NCT_VOOM_RSCRIPT","Rscript"),"--vanilla",ROOT/"environment/check.R","voom",*libs)
    raw_banks=bool({"core","cortex"}.intersection(tracks))
    if raw_banks or "mixtures" in tracks:
        call(os.environ.get("NCT_BANK_PYTHON","python"),"-B","-c","import numpy,pandas,h5py,scipy; assert (numpy.__version__,pandas.__version__,h5py.__version__,scipy.__version__)==('2.2.6','2.2.3','3.13.0','1.15.3')",site="NCT_BANK_SITE")
    if raw_banks:
        libs=[v for v in os.environ.get("NCT_BANK_R_LIBS","").split(os.pathsep) if v]
        call(os.environ.get("NCT_BANK_RSCRIPT","Rscript"),"--vanilla",ROOT/"environment/check.R","banks",*libs)
    if "core" in tracks:
        libs=[v for v in os.environ.get("NCT_BANK_R_LIBS","").split(os.pathsep) if v]
        if len(libs) not in (1,2):raise ValueError("Set NCT_BANK_R_LIBS to the main pinned study library and, optionally, its MuSiC library.")
        call(os.environ.get("NCT_BANK_RSCRIPT","Rscript"),"--vanilla",ROOT/"environment/check.R","core",*libs)
    if "mixtures" in tracks:
        call(os.environ.get("NCT_MIXTURE_PYTHON","python"),"-B","-c","import sys,numpy,pandas,scipy; assert sys.version_info[:3]==(3,12,13) and (numpy.__version__,pandas.__version__,scipy.__version__)==('2.5.3','2.3.3','1.18.1')",site="NCT_MIXTURE_SITE")
    print("Selected runtime profiles verified:",", ".join(tracks),flush=True)

def upstream(w,offline):
    repo=w/"software"/"normcouple"
    git=os.environ.get("GIT","git")
    if not (repo/".git").is_dir():
        if offline:raise FileNotFoundError(f"Offline: provide a clean checkout at {repo} (see README)")
        repo.parent.mkdir(parents=True,exist_ok=True)
        call(git,"-c","core.autocrlf=false","clone","--depth","1","--branch","V2.2.2","https://github.com/fanjin2020/normcouple-tx.git",repo)
    def read(*args):return subprocess.check_output([git,"-C",str(repo),*args],text=True).strip()
    if read("rev-parse","HEAD")!=COMMIT or read("status","--porcelain","--untracked-files=normal"):
        raise ValueError("Upstream reference engine must be the unmodified pinned commit")
    return repo


def rebuild_refs(w,raw,repo,a):
    py=os.environ.get("NCT_BANK_PYTHON","python");r=os.environ.get("NCT_BANK_RSCRIPT","Rscript")
    libs=[v for v in os.environ.get("NCT_BANK_R_LIBS","").split(os.pathsep) if v]
    args=[s for v in libs for s in ("--r-library",v)]
    call(py,"-B","-c","import numpy,pandas,h5py,scipy;assert (numpy.__version__,pandas.__version__,h5py.__version__,scipy.__version__)==('2.2.6','2.2.3','3.13.0','1.15.3')",site="NCT_BANK_SITE")
    banks=w/"reference_banks"
    call(py,"-B",repo/"reproduce.py","rebuild-inputs","--source-dir",raw,"--output",banks,"--rscript",r,*args,site="NCT_BANK_SITE")
    return banks


def raw_inputs(tr,a):
    return [tr]+(["banks"] if tr in ("core","cortex") else [])


def prep(tr,w,out,a):
    raw=w/"raw"
    for n,v in CATALOG.items():
        if set(raw_inputs(tr,a)).intersection(v["tracks"]):
            if digest(need(raw/n))!=v["sha256"]:raise ValueError(f"Raw checksum mismatch: {n}")
    if tr in ("blood","flow"):
        call(sys.executable,"-B",ROOT/"02_preprocess/prepare.py",tr,raw,out,a.rscript)
    elif tr=="physical":call(sys.executable,"-B",ROOT/"02_preprocess/physical_meta.py",raw,out)
    elif tr=="public-blood":
        call(sys.executable,"-B",ROOT/"02_preprocess/public_blood.py",raw,out)
        call(a.rscript,"--vanilla",ROOT/"02_preprocess/public_blood.R",raw,w/"prepared/blood",out,ROOT/"02_preprocess/ensembl_entrez_one_to_one.csv.gz")
    elif tr=="renal":call(sys.executable,"-B",ROOT/"02_preprocess/renal.py",raw,out)
    elif tr=="cortex":
        from cortex import prepare
        repo=upstream(w,a.offline);banks=rebuild_refs(w,raw,repo,a)
        def generate_signatures(sig):
            call(os.environ.get("NCT_BANK_PYTHON","python"),"-B",ROOT/"02_preprocess/reference_signatures.py",repo,banks,sig,raw,out/"genes.csv",site="NCT_BANK_SITE")
        prepare(raw,out,a.rscript,generate_signatures)
    elif tr=="core":
        banks=rebuild_refs(w,raw,upstream(w,a.offline),a)
        call(os.environ.get("NCT_BANK_PYTHON","python"),"-B",upstream(w,a.offline)/"reproduce.py","prepare-inputs","--output",banks,"--cache-root",raw,*([] if a.offline else ["--allow-downloads"]),site="NCT_BANK_SITE")
        (out/"inputs.json").write_text(json.dumps(write_tree(banks))+"\n")
    else:
        call(os.environ.get("NCT_BANK_PYTHON","python"),"-B",ROOT/"02_preprocess/pseudobulk.py",upstream(w,a.offline),raw,out,site="NCT_BANK_SITE")


def analyze(tr,w,out,a):
    p=need(w/"prepared"/tr)
    if tr=="blood":
        for name in ("all59","shared_flowcell47"):
            d=out/name;d.mkdir()
            R(a.rscript,"endpoint.R",p/name,d,ROOT/"03_analyze/fixed_response.R")
            R(a.rscript,"decisions.R",d/"genes.csv",d/"summary.csv",d)
            call(sys.executable,"-B",ROOT/"03_analyze/peer_budget.py",d)
        for name,script,params in [("orientation","orientation.R",[p/"shared_flowcell47"]),("angle","angle_scan.R",[p/"shared_flowcell47"]),("path","blood_path.R",[p,w/"raw",out])]:
            d=out/name;d.mkdir();R(a.rscript,script,*params,d,*([ROOT/"03_analyze/geometry.R"] if name=="angle" else []))
        d=out/"continuous";d.mkdir();R(a.rscript,"paths/blood_oracle.R",p,d)
        call(sys.executable,"-B",ROOT/"03_analyze/paths/small_cohorts.py","blood",d,p)
        if a.with_edger:
            d=out/"count_model";d.mkdir()
            libs=[v for v in os.environ.get("NCT_EDGER_LIBS","").split(os.pathsep) if v]
            call(sys.executable,"-B",ROOT/"03_analyze/count_model/refit.py",w/"raw",p,d,os.environ.get("NCT_EDGER_RSCRIPT",a.rscript),*libs)
    elif tr=="physical":
        call(sys.executable,"-B",ROOT/"03_analyze/physical.py",w/"raw",p,out)
        R(a.rscript,"physical_check.R",w/"raw",p,out)
    elif tr=="public-blood":
        R(a.rscript,"rank_candidates.R",w/"prepared/blood",w/"results/blood",out)
        R(a.rscript,"public_blood_grid.R",p,out,"GSE72509","GSE171110","GSE154918","GSE154918_WIMR")
        R(a.rscript,"replication_yield.R",out)
    elif tr=="renal":
        call(sys.executable,"-B",ROOT/"03_analyze/renal/fit.py",p,out,a.rscript)
        R(a.rscript,"renal/renal_oracle.R",out)
        call(sys.executable,"-B",ROOT/"03_analyze/paths/small_cohorts.py","renal",out)
    elif tr=="flow":
        R(a.rscript,"flow_composition.R",p,out)
        R(a.rscript,"flow_slopes.R","external",p,w/"raw",out)
    elif tr=="core":
        import shutil
        repo=upstream(w,a.offline);banks=w/"reference_banks"
        if json.loads((p/"inputs.json").read_bytes())!=write_tree(banks):raise ValueError("Core input identity changed")
        libs=[v for v in os.environ.get("NCT_BANK_R_LIBS","").split(os.pathsep) if v]
        if not libs:raise ValueError("Set NCT_BANK_R_LIBS to the pinned package library")
        run=w/"core_fit"
        args=["--profile","full","--inputs",banks,"--external-bulk-cache",w/"raw","--work",run,"--rscript",os.environ.get("NCT_BANK_RSCRIPT","Rscript"),"--r-library",libs[0],"--workers",str(a.workers)]
        if len(libs)>1:args+=["--music-library",libs[1]]
        args+=["--resume"]
        py=os.environ.get("NCT_BANK_PYTHON","python")
        call(py,"-B",repo/"reproduce.py","run","--stage","all",*args,*([] if a.offline else ["--allow-downloads"]),site="NCT_BANK_SITE")
        for n in (2,8,10,13,17,19):
            name=f"TableS{n}.csv";shutil.copyfile(need(run/"final/data"/name),out/name)
        for src,dest in [("marker_grid/final_results/grid_paired_vs_TMM.csv","grid_contrasts.csv"),("mechanism/final_results/summary.csv","mechanism.csv"),("cross_method/final/paired_precision.csv","paired_precision.csv")]:
            shutil.copyfile(need(run/src),out/dest)
        call(py,"-B",ROOT/"03_analyze/core_probes.py",repo,run,out,os.environ.get("NCT_BANK_RSCRIPT","Rscript"),*libs,site="NCT_BANK_SITE")
    elif tr=="cortex":
        for ref in ("LIBD","SEAAD"):
            base=out/ref;base.mkdir()
            for mode in (["hc3","voom"] if a.with_voom else ["hc3"]):
                d=base/mode;d.mkdir()
                R(a.rscript if mode=="hc3" else os.environ.get("NCT_VOOM_RSCRIPT","Rscript"),"endpoints_cortex.R",p,ref,d,mode)
                R(a.rscript,"decisions.R",d/"estimates.csv","-",d);call(sys.executable,"-B",ROOT/"03_analyze/peer_budget.py",d)
            call(sys.executable,"-B",ROOT/"03_analyze/paths/run_paths.py",p,ref,base/"paths")
        R(a.rscript,"exclusion.R",p,out)
        call(sys.executable,"-B",ROOT/"03_analyze/projection.py","cortex",p,out)
        R(a.rscript,"paths/curve.R",p,out/"LIBD/curve.csv")
        R(a.rscript,"paths/oracle.R",p,out/"LIBD")
    else:
        call(os.environ.get("NCT_MIXTURE_PYTHON","python"),"-B",ROOT/"03_analyze/run_mixtures.py",p,out,site="NCT_MIXTURE_SITE")
        R(a.rscript,"scenarios.R",out)
        call(sys.executable,"-B",ROOT/"03_analyze/projection.py","mixtures",out,out)
        import shutil
        shutil.copyfile(p/"paired_libraries.csv",out/"TableS22.csv")


def write_tree(out):
    return {p.relative_to(out).as_posix():digest(p) for p in sorted(out.rglob("*")) if p.is_file() and p.name!=".completed.json"}


def source_version():
    dirs={"01_download","02_preprocess","03_analyze","04_export","05_figures","environment"}
    files=[p for p in ROOT.rglob("*") if p.is_file() and (p in {ROOT/"reproduce.py",ROOT/"run.sh"} or p.relative_to(ROOT).parts[0] in dirs) and p.suffix in {".py",".R",".sh",".txt",".json",".tsv",".csv",".gz"}]
    # Native Path sorting differs on Windows and Linux. Sort portable names.
    rows=sorted((p.relative_to(ROOT).as_posix(),digest(p)) for p in files)
    return hashlib.sha256("".join(f"{name}:{value}\n" for name,value in rows).encode()).hexdigest()


def execute(a):
    if sys.flags.optimize:raise RuntimeError("Do not disable the numerical checks with -O")
    if a.command=="catalog":
        for tr in (*TRACKS,"banks"):print(tr,":",", ".join(n for n,v in CATALOG.items() if tr in v["tracks"]))
        return
    tracks=list(dict.fromkeys(a.track or TRACKS))
    if not a.track and a.command in ("doctor","all","analyze"):
        a.with_voom=a.with_edger=True
    if "public-blood" in tracks:tracks=["blood",*[v for v in tracks if v!="blood"]]
    if a.command in ("doctor","all"):
        doctor(a,tracks)
        if a.command=="doctor":return
    if not a.work:raise ValueError("Set --work to an external run directory")
    w=a.work.resolve()
    if w==ROOT or ROOT in w.parents or w in ROOT.parents:raise ValueError("--work must not overlap the source tree")
    w.mkdir(parents=True,exist_ok=True)
    if a.command=="combine-figures":
        for tr in ("cortex","blood","mixtures","flow","core"):
            prev=w/"results"/tr; rec=json.loads(need(prev/".completed.json").read_bytes())
            if rec["plan"]["version"]!=source_version() or rec["files"]!=write_tree(prev):raise ValueError(f"Unverified result directory: {prev}")
        import shutil
        target=w/"paper_outputs"
        if target.exists():raise FileExistsError(target)
        with tempfile.TemporaryDirectory(dir=w) as temp:
            d=Path(temp)/"output"
            call(a.plot_python,"-B",ROOT/"05_figures/draw.py","composites",w/"results",d,site="NCT_PLOT_SITE")
            for tr,names in {"cortex":["Figure_1","Figure_2","Graphical_Abstract"],"blood":["Figure_S3","Figure_S4"],"flow":["Figure_5"],"mixtures":["Figure_S2"],"core":["Figure_S1","Figure_S5"]}.items():
                folder=w/"figures"/tr;stamp=json.loads(need(folder/".completed.json").read_bytes())
                if stamp["plan"]["version"]!=source_version() or stamp["files"]!=write_tree(folder) or stamp["plan"]["dependencies"]["predecessor"]!=digest(w/"results"/tr/".completed.json"):raise ValueError(f"Unverified figure stage: {folder}")
                for n in names:
                    for ext in (".png",".pdf"):shutil.copyfile(need(folder/(n+ext)),d/(n+ext))
                for src in sorted((folder/"source_data").glob("*.csv")):
                    dst=d/"source_data"/src.name
                    dst.parent.mkdir(exist_ok=True)
                    if dst.exists():
                        if digest(src)!=digest(dst):raise ValueError(f"Conflicting figure data: {src.name}")
                    else:shutil.copyfile(src,dst)
            from cross_track import run as tradeoffs
            tradeoffs(w/"results",d)
            from tables import export_peer_comparison
            export_peer_comparison(w/"results", d/"endpoint_peer_comparison.csv")
            inputs={f"{kind}/{tr}":digest(w/kind/tr/".completed.json") for tr in ("cortex","blood","mixtures","flow","core") for kind in ("results","figures")}
            (d/".completed.json").write_text(json.dumps({"version":source_version(),"inputs":inputs,"files":write_tree(d)},indent=2)+"\n",encoding="utf8")
            d.rename(target)
        print(target);return
    if sys.version_info[:3]!=(3,12,14):raise RuntimeError("Driver requires Python 3.12.14.")
    version=source_version()
    dirs={"preprocess":"prepared","analyze":"results","export":"tables","figures":"figures"}
    lock=w/".active"
    with lock.open("x") as f:f.write(str(os.getpid()))
    try:
        stages=STAGES if a.command=="all" else [a.command]
        for st in stages:
            if st=="download":
                names={n for tr in tracks for n in raw_inputs(tr,a)}
                fetch(names,w/"raw",a.mirror,a.offline,a.cache_root)
                if {"mixtures","core","cortex"}.intersection(tracks):upstream(w,a.offline)
                continue
            for tr in tracks:
                d=w/dirs[st]/tr; d.parent.mkdir(exist_ok=True)
                if st=="preprocess":
                    deps={n:digest(need(w/"raw"/n)) for n,v in CATALOG.items() if set(raw_inputs(tr,a)).intersection(v["tracks"])}
                else:
                    prev=w/("prepared" if st=="analyze" else "results")/tr
                    seal=need(prev/".completed.json")
                    previous=json.loads(seal.read_bytes())
                    if previous["plan"]["version"]!=version or previous["files"]!=write_tree(prev):raise ValueError(f"Changed predecessor or analysis code: {prev}")
                    deps={"predecessor":digest(seal)}
                    if tr=="cortex" and st=="figures":
                        prepared=w/"prepared"/tr;receipt=need(prepared/".completed.json")
                        if previous["plan"]["dependencies"]["predecessor"]!=digest(receipt) or json.loads(receipt.read_bytes())["files"]!=write_tree(prepared):
                            raise ValueError("Cortical design and fitted results do not share verified inputs")
                        deps["prepared"]=digest(receipt)
                if tr=="public-blood" and st in ("preprocess","analyze"):
                    parent=w/("prepared" if st=="preprocess" else "results")/"blood"
                    stamp=need(parent/".completed.json")
                    primary=json.loads(stamp.read_bytes())
                    if primary["plan"]["version"]!=version or primary["files"]!=write_tree(parent):raise ValueError("Changed primary blood inputs")
                    deps["blood"]=digest(stamp)
                expected={"version":version,"track":tr,"stage":st,"dependencies":deps,
                          "with_voom":bool(a.with_voom and tr=="cortex" and st=="analyze"),
                          "with_edger":bool(a.with_edger and tr=="blood" and st=="analyze")}
                if d.exists():
                    rec=json.loads(need(d/".completed.json").read_bytes())
                    if rec["plan"]!=expected or rec["files"]!=write_tree(d):
                        raise ValueError(f"Changed or incomplete {d}; use a new work directory. No outputs overwritten.")
                    print("VERIFIED",tr,st,flush=True);continue
                with tempfile.TemporaryDirectory(prefix=".stage-",dir=d.parent) as tmp:
                    out=Path(tmp)/"output";out.mkdir()
                    print("RUN",tr,st,flush=True)
                    if st=="preprocess":prep(tr,w,out,a)
                    elif st=="analyze":analyze(tr,w,out,a)
                    elif st=="export":
                        from tables import export
                        export(tr,w/"results"/tr,out)
                    else:
                        call(a.plot_python,"-B",ROOT/"05_figures/draw.py",tr,w/"results"/tr,out,site="NCT_PLOT_SITE")
                    files=write_tree(out)
                    if not files:raise ValueError(f"No {st} outputs produced for {tr}")
                    (out/".completed.json").write_text(json.dumps({"plan":expected,"files":files},indent=2)+"\n",encoding="utf8")
                    out.rename(d)
                print("DONE",tr,st,flush=True)
    finally:lock.unlink()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["all",*STAGES,"doctor","catalog","combine-figures"])
    p.add_argument("--work",type=Path)
    p.add_argument("--track",action="append",choices=TRACKS)
    p.add_argument("--mirror",action="append",default=[],type=Path,help="Directory of unchanged public source files, not results")
    p.add_argument("--cache-root",action="append",default=[],type=Path,help="Search nested cache directories for public inputs matching the deposit SHA-256")
    p.add_argument("--offline",action="store_true")
    p.add_argument("--rscript",default=R44,help="R 4.4.2")
    p.add_argument("--plot-python",default=os.environ.get("NCT_PLOT_PYTHON",sys.executable))
    p.add_argument("--with-voom",action="store_true",help="Also fit frozen voom contrasts using NCT_VOOM_RSCRIPT (R 4.5.3)")
    p.add_argument("--with-edger",action="store_true",help="Also run independent NB/QL endpoint fits using the fixed count-model R profile")
    p.add_argument("--workers",type=int,default=4,help="Process workers for the full native core benchmarks")
    execute(p.parse_args())
