"""Render figures from completed analysis outputs."""
import argparse
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
import scipy
from framework import framework
from figure2 import draw as path_plot
from flow import draw as flow_plot
from graphical import graphical
from panels import draw_alignment,draw_attribution,PAIR
from peer_figure import proof
from style import one,read,theme
from supplement import power,scatter,controls,draw_paired_direction,draw_angle

def verify_receipts(results, prepared):
    import hashlib, json
    def sha(path):
        with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
    def verified(directory,stage,track):
        receipt=directory/".completed.json";rec=json.loads(receipt.read_bytes())
        if (rec["plan"]["stage"],rec["plan"]["track"])!=(stage,track) or not rec["files"]:
            raise ValueError(f"Invalid receipt: {receipt}")
        actual={p.relative_to(directory).as_posix() for p in directory.rglob("*") if p.is_file() and p.name!=".completed.json"}
        if set(rec["files"])!=actual:raise ValueError(f"File inventory differs from {receipt}")
        for name,expected in rec["files"].items():
            path=(directory/name).resolve()
            if directory.resolve() not in path.parents or sha(path)!=expected:
                raise ValueError(f"Changed input in {receipt}: {name}")
        return rec
    origin=verified(prepared,"preprocess","cortex")["plan"]["version"]
    for track in ("cortex","blood","mixtures","flow","core"):
        rec=verified(results/track,"analyze",track)
        if rec["plan"]["version"]!=origin:raise ValueError(f"Mixed analysis versions: {track}")
        if track=="cortex" and rec["plan"]["dependencies"]["predecessor"]!=sha(prepared/".completed.json"):
            raise ValueError("Cortical fits use a different prepared design")

def render_fresh(track,result,out,prepared=None,event_source=None):
    if track=="blood":
        draw_paired_direction(read(result/"orientation/direction_paired_contrasts.csv"),out)
        draw_angle(read(result/"angle/angle_summary.csv"),out)
    elif track=="flow":
        flow_plot(*[read(result/n) for n in ("external_composition.csv","external_intervals.csv","external_genes.csv")],out)
    elif track=="cortex":
        b=result/"LIBD"
        if prepared is None:prepared=result.parents[1]/"prepared/cortex"
        traj=framework(prepared,b,out)
        stats=one(read(b/"paths/logratio/path_totals.csv"),path="linear")
        grid=one(read(b/"paths/grid.csv"),path="linear",points=len(traj[0]))
        donors=len(read(prepared/"samples.csv"))
        assert int(grid["family"])==sum(traj[-1])
        if "donors" in grid:
            assert int(grid["donors"])==donors
        else:
            # Early receipts only record the family. Check the actual subject axis.
            subjects=[r["subject"] for r in read(prepared/"samples.csv")]
            assert len(set(subjects))==donors==288
            assert (prepared/"y.bin").stat().st_size==8*donors*int(grid["family"])
        if event_source:
            sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"06_events"))
            from figures import make
            check=one(read(event_source/"paths.csv"),cohort="cortex",path="linear")
            assert all(int(check[key])==int(grid[field]) for key,field in
                       [("switching","witnessed"),("family","family")])
            make(out,event_source)
        else:
            path_plot(b,traj,out)
            graphical(out,traj,proof(b/"hc3",out),stats,donors)
    elif track=="physical":
        f,axes=plt.subplots(1,2,sharey=True,figsize=(7.4,3.5))
        for ax,(label,n) in zip(axes,(("NCBI","mixture_summary.csv"),("Submitter","author_mixture_summary.csv"))):
            z=read(result/n);ax.bar(range(len(z)),[100*float(r["rmse"]) for r in z],color=["#347a83","#a75135"]*2)
            ax.set_title(label);ax.set_xticks(range(len(z)),[r["library"]+"\n"+r["rule"] for r in z],fontsize=7)
        axes[0].set_ylabel("RNA-fraction RMSE (pp)");f.subplots_adjust(left=.11,right=.98,bottom=.22,top=.86);f.savefig(out/"physical_RMSE.pdf");plt.close(f)
    elif track=="public-blood":
        z=read(result/"validation_yield.csv")
        f,ax=plt.subplots(figsize=(6,3.4))
        for k,name in (("A","Baseline"),("B","Endpoint consensus"),("C","Audit ranking")):
            s=sorted((r for r in z if r["rule"]==k),key=lambda r:int(r["k"]))
            ax.plot([int(r["k"]) for r in s],[int(r["confirmed"]) for r in s],"o-",label=name)
        ax.legend(frameon=False);ax.set(xlabel="Discovery candidates selected",ylabel="Confirmed in GSE72509")
        f.subplots_adjust(left=.14,right=.97,bottom=.20,top=.88);f.savefig(out/"external_replication.pdf");plt.close(f)
    elif track=="renal":
        z=read(result/"renal_discrepancy.csv")[:3]
        f,ax=plt.subplots(figsize=(6,3.4))
        ax.barh([r["contrast"] for r in z],[float(r["estimate_pp"]) for r in z],color=["#347a83","#347a83","#a75135"])
        ax.set_xlabel("Composition discrepancy (percentage points)");f.subplots_adjust(left=.18,right=.95,bottom=.21,top=.86)
        f.savefig(out/"renal_discrepancy.pdf");plt.close(f)
    elif track=="core":
        power(read(result/"mechanism.csv"),out);controls(read(result/"paired_precision.csv"),out)
    elif track=="mixtures":
        scatter(read(result/"scenario_points.csv"),out)
        rows=read(result/"alignment/summary.csv")
        u=[r for r in rows if r["metric"]=="fdp" and r["outcome"]=="null" and r["probe"]=="measured_test" and r["method"] in ("count_broad","count_fixed")]
        if len(u)!=4:raise ValueError("Missing donor summaries for the two panels and directions")
        f,ax=plt.subplots(figsize=(6,3.5))
        for i,r in enumerate(sorted(u,key=lambda a:(a["direction"],a["method"]))):
            v=np.array([float(r[k])*100 for k in ("donor_low","mean","donor_high")])
            ax.hlines(i,v[0],v[2],color="#347a83");ax.plot(v[1],i,"o",color="#347a83")
            ax.text(0,i,r["direction"]+" / "+r["method"].replace("count_",""),ha="right",va="center",transform=ax.get_yaxis_transform())
        ax.set(yticks=[],xlabel="Empirical global-null FDR (%)");ax.axvline(5,ls="--",lw=.8,color="#888")
        f.subplots_adjust(left=.3,right=.96,top=.87,bottom=.22)
        f.savefig(out/"mixture_FDR.pdf");plt.close(f)
    else:raise ValueError(track)

def composites(results,out):
    """Figure 3 needs all six endpoint comparisons; Figure 4 needs two tracks."""
    parts,peers=[],[]
    for key,_,_ in PAIR:
        bits=key.split("_");d=(results/"cortex"/bits[-1]/bits[1].lower() if bits[0]=="cortex" else results/"blood"/key.removeprefix("blood_HC3_"))
        if not (d/"cube_counts.csv").is_file(): raise ValueError(f"Need all six fits including --with-voom: {d}")
        ws=read(d/"peer_witnesses.csv")
        if len(ws)!=len({r["gene"] for r in ws}):raise ValueError(f"Repeated crossing gene: {key}")
        peers.extend(dict(row,pair=key) for row in ws)
        counts=read(d/"cube_counts.csv")
        for direction in ("gain","loss"):
            nums={int(v["minimum_parts"]):int(v["Freq"]) for v in counts if v["direction"]==direction}
            cnt=[nums.get(i,0) for i in (1,2,3)]
            parts.append(dict(pair=key,direction=direction,genes=sum(cnt),**dict(zip(("one_part_suffices","two_minimum","all_three_needed"),cnt))))
            by=[v for v in ws if v["direction"]==direction]; p=one(read(d/"peer_summary.csv"),direction=direction)
            if len(by)!=sum(cnt) or len(by)!=int(p["changes"]) or sum(int(r["minimum_peers"])>0 for r in by)!=int(p["positive"]):
                raise ValueError(f"Crossing/peer tables disagree: {key}, {direction}")
    draw_attribution(parts,peers,proof(results/"cortex/LIBD/hc3",out),out)
    draw_alignment(read(results/"mixtures/alignment/summary.csv"),read(results/"blood/orientation/direction_geometry.csv"),
                   read(results/"blood/orientation/direction_paired_contrasts.csv"),read(results/"blood/angle/angle_summary.csv"),out)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("mode",choices=["blood","flow","cortex","mixtures","renal","public-blood","physical","core","composites","artwork"])
    p.add_argument("result",type=Path);p.add_argument("out",type=Path)
    p.add_argument("--prepared",type=Path,help="Prepared cortex directory from the same run (default: work/prepared/cortex)")
    p.add_argument("--event-source",type=Path,help="Event CSV directory for the submitted Figure 2 and graphical abstract")
    p.add_argument("--verify-seals",action="store_true",help="For artwork, verify complete input receipts including the cortex design")
    a=p.parse_args()
    if a.event_source and a.mode not in ("cortex","artwork"):p.error("--event-source needs cortex or artwork")
    if sys.flags.optimize or (matplotlib.__version__,np.__version__,scipy.__version__)!=("3.10.1","2.2.6","1.15.3"):
        raise RuntimeError("Use the pinned reference/plot environment without -O")
    if a.verify_seals and a.mode!="artwork":p.error("--verify-seals requires artwork mode")
    if a.mode=="artwork":
        if a.prepared is None:a.prepared=a.result.parent/"prepared/cortex"
        for b in (a.result.resolve(),a.prepared.resolve()):
            if b==a.out.resolve() or b in a.out.resolve().parents or a.out.resolve() in b.parents:
                p.error("Artwork output must be separate from both input directories")
        if a.verify_seals:verify_receipts(a.result,a.prepared)
    a.out.mkdir(parents=True,exist_ok=True)
    theme()
    if a.mode=="composites":composites(a.result,a.out)
    elif a.mode=="artwork":
        render_fresh("cortex",a.result/"cortex",a.out,a.prepared,a.event_source)
        composites(a.result,a.out)
        render_fresh("flow",a.result/"flow",a.out)
        render_fresh("blood",a.result/"blood",a.out)
        render_fresh("core",a.result/"core",a.out)
        scatter(read(a.result/"mixtures/scenario_points.csv"),a.out)
    else:render_fresh(a.mode,a.result,a.out,a.prepared,a.event_source)
