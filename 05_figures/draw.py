"""Render figures from completed analysis outputs."""
import argparse
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np
from framework import framework
from figure2 import draw as path_plot
from flow import draw as flow_plot
from graphical import graphical
from panels import draw_alignment,draw_attribution,draw_paired_direction,draw_angle,PAIR
from supplement import power,scatter,controls
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"04_export"))
from tables import read

def worked(rows):
    return next(r for r in rows if r["gene"]=="429")

def render_fresh(track,result,out):
    if track=="blood":
        draw_paired_direction({"direction_paired_contrasts.csv":read(result/"orientation/direction_paired_contrasts.csv")},out)
        draw_angle({"angle_summary.csv":read(result/"angle/angle_summary.csv")},out)
    elif track=="flow":
        flow_plot(*[read(result/n) for n in ("external_composition.csv","external_intervals.csv","external_genes.csv")],out)
    elif track=="cortex":
        b=result/"LIBD"
        curve=read(b/"curve.csv"); stats=next(r for r in read(b/"paths/logratio/path_totals.csv") if r["path"]=="linear")
        grid=next(r for r in read(b/"paths/grid.csv") if r["path"]=="linear" and int(r["points"])==len(curve))
        framework(out);path_plot(curve,read(b/"paths/comparison.csv"),stats,out/"Figure_2")
        graphical(out,curve,worked(read(b/"hc3/peer_witnesses.csv")),worked(read(b/"hc3/decisions.csv.gz")),grid)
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
    parts,peers,worked_gene=[],[],None
    for key,_,_ in PAIR:
        bits=key.split("_");d=(results/"cortex"/bits[-1]/bits[1].lower() if bits[0]=="cortex" else results/"blood"/key.removeprefix("blood_HC3_"))
        if not (d/"cube_counts.csv").is_file(): raise ValueError(f"Need all six fits including --with-voom: {d}")
        peers.extend(dict(row,pair=key) for row in read(d/"peer_witnesses.csv"))
        counts=read(d/"cube_counts.csv")
        for direction in ("gain","loss"):
            nums={int(v["minimum_parts"]):int(v["Freq"]) for v in counts if v["direction"]==direction}
            cnt=[nums.get(i,0) for i in (1,2,3)]
            parts.append(dict(pair=key,direction=direction,genes=sum(cnt),**dict(zip(("one_part_suffices","two_minimum","all_three_needed"),cnt))))
        if key=="cortex_HC3_LIBD":worked_gene=worked(read(d/"decisions.csv.gz"))
    r={n:read(results/"blood/orientation"/n) for n in ("direction_geometry.csv","direction_paired_contrasts.csv")}
    s={"worked":[worked_gene],"alignment":read(results/"mixtures/alignment/summary.csv")}
    draw_attribution(s,dict(r,**{"cube_summary.csv":parts,"budget_gene_witness.csv":peers}),out)
    draw_alignment(s,r,out)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("mode",choices=["blood","flow","cortex","mixtures","renal","public-blood","physical","core","composites"]);p.add_argument("result",type=Path);p.add_argument("out",type=Path);a=p.parse_args()
    if matplotlib.__version__!="3.10.1":raise RuntimeError("Plotting requires matplotlib 3.10.1")
    a.out.mkdir(parents=True,exist_ok=True)
    if a.mode=="composites":composites(a.result,a.out)
    else:render_fresh(a.mode,a.result,a.out)
