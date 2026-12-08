"""Draw Figures 3, 4, S3 and S4 from the current fit and simulation summaries."""
from __future__ import annotations

from collections import defaultdict


import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.transforms import Bbox
import numpy as np

INK, MUTED = "#202D39", "#5E6B77"
BROAD, FIXED = "#B6533D", "#276A83"
ALIGNED, ORTH = "#B6533D", "#267C6C"
PART = ("#416581", "#8BA5B1", "#C75E42")
GRID = "#E3E8EC"

PAIR = (
    ("cortex_HC3_LIBD", "loss", "LIBD HC3"),
    ("cortex_HC3_SEAAD", "loss", "SEA-AD HC3"),
    ("cortex_voom_LIBD", "loss", "LIBD voom"),
    ("cortex_voom_SEAAD", "loss", "SEA-AD voom"),
    ("blood_HC3_all59", "gain", "Blood, all donors"),
    ("blood_HC3_shared_flowcell47", "gain", "Blood, shared flow cell"),
)

mpl.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 8.5, "axes.labelsize": 8.5, "axes.titlesize": 9.2,
    "axes.titleweight": "bold", "axes.labelcolor": INK, "axes.edgecolor": MUTED,
    "text.color": INK, "xtick.color": MUTED, "ytick.color": INK, "axes.linewidth": .7,
    "xtick.major.size": 3, "ytick.major.size": 0, "axes.spines.top": False,
    "axes.spines.right": False, "pdf.fonttype": 42, "axes.unicode_minus": False,
    "savefig.facecolor": "white", "figure.facecolor": "white",
})


def heading(ax, letter, title):
    ax.set_title(f"{letter}  {title}", loc="left", pad=8, color=INK)
    ax.set_axisbelow(True)


def save(fig, prefix, vertical_padding=None):
    bbox = None
    if vertical_padding is not None:
        bottom, top = vertical_padding
        width, height = fig.get_size_inches()
        bbox = Bbox.from_bounds(0, -bottom, width, height + bottom + top)
    fig.savefig(prefix.with_suffix(".pdf"), bbox_inches=bbox,
                metadata={"Creator":"Matplotlib", "CreationDate":None, "ModDate":None})
    fig.savefig(prefix.with_suffix(".png"), dpi=450, bbox_inches=bbox)
    plt.close(fig)


def draw_alignment(source, results, out):
    summary = source["alignment"]
    vals = {tuple(r[k] for k in ("direction", "probe", "outcome", "method", "metric")): r for r in summary}
    assert len(vals) == len(summary)
    dirs, panel = ("Astro", "Micro"), ("count_broad", "count_fixed")
    geo = {r["arm"]: r for r in results["direction_geometry.csv"] if r["geometry"] == "TMM_binary"}
    cr = {r["dose"]: r for r in results["direction_paired_contrasts.csv"]
          if (r["geometry"], r["scenario"]) == ("TMM_binary", "null")}

    def pick(d, m, metric, when):
        a = vals[d, when, "null", m, metric]
        assert int(a["n_finite_donors"]) == 12
        u = 100 if metric == "fdp" else 1
        return [u * float(a[k]) for k in ("mean", "donor_low", "donor_high")]

    fig, axes = plt.subplots(2, 2, figsize=(6.35, 4.72))
    fig.subplots_adjust(left=.204, right=.977, top=.855, bottom=.12, hspace=.84, wspace=.47)
    ax, bx, cx, dx = axes.ravel()
    heading(ax, "A", "Library probe")
    yy = [3.1, 2.25, 1.08, .23]
    for j, (d, m) in enumerate((d, m) for d in dirs for m in panel):
        x, *_ = pick(d, m, "fdp", "baseline")
        y, *_ = pick(d, m, "fdp", "measured_test")
        c = (BROAD, FIXED)[j % 2]
        ax.hlines(yy[j], x, y, color=c, linewidth=1.55)
        ax.scatter(x, yy[j], s=26, facecolors="white", edgecolors=c, marker="s", linewidths=1.05, zorder=3)
        ax.scatter(y, yy[j], s=22, color=c, zorder=4)
    ax.axvline(5, color=MUTED, lw=.8, ls=(0, (3, 3)), zorder=0)
    ax.set(xlim=(0, 68), ylim=(-.14, 3.46), xticks=[0,20,40,60], yticks=yy,
           yticklabels=["Astrocytic / broad", "Astrocytic / fixed", "Microglial / broad", "Microglial / fixed"],
           xlabel="Global-null FDR (%)")
    ax.tick_params(axis="y", labelsize=7.4)
    ax.spines["left"].set_visible(False)

    def errplot(aa, letter, title, metric, ticks, xmax):
        heading(aa, letter, title)
        for j, d in enumerate(dirs):
            for k, m in enumerate(panel):
                v, l, h = pick(d, m, metric, "measured_test")
                c = (BROAD, FIXED)[k]
                ypos = 1-j + (.115 if not k else -.115)
                aa.errorbar(v, ypos, xerr=[[v-l], [h-v]], fmt=("o" if not k else "s"),
                            color=c, ms=4, mfc=(c if not k else "white"), capsize=2.2, lw=1.05)
        aa.set(xlim=(0, xmax), ylim=(-.35,1.35), yticks=[1,0], yticklabels=["Astrocytic", "Microglial"], xticks=ticks)
        aa.spines["left"].set_visible(False)
        aa.xaxis.grid(color=GRID, linewidth=.7)
    errplot(bx, "B", "Overall fraction error", "rmse", [0,.05,.10,.15], .16)
    bx.set_xlabel("RNA-fraction RMSE")
    errplot(cx, "C", "Error aligned with exposure", "common_axis_error_norm", [0,.05,.10,.15,.20], .228)
    cx.set_xlabel("Exposure-aligned error norm")

    heading(dx, "D", "Matched-RMSE stress test")
    for label, color, col in [("Aligned", ALIGNED, "aligned_fdr"), ("Orthogonal", ORTH, "orth_fdr")]:
        dx.plot([0,1], [100*float(cr[x][col]) for x in ("low","high")], marker=("o" if label=="Aligned" else "s"),
                ms=4.4, lw=1.35, color=color, label=label)
    dx.axhline(5,color=MUTED,lw=.8,ls=(0,(3,3)),zorder=0)
    dx.set(xlim=(-.25,1.25), ylim=(-3,108), xticks=[0,1],
           xticklabels=[f"{float(geo[f'aligned_plus_{d}']['rmse']):.5f}" for d in ("low","high")],
           yticks=[0,25,50,75,100], xlabel="Matched RNA-fraction RMSE", ylabel="FDR (%)")
    dx.yaxis.grid(color=GRID,lw=.7)
    dx.legend(loc="center left", bbox_to_anchor=(.03,.48), frameon=False, fontsize=7.1,
              handlelength=1.25, labelspacing=.34, borderaxespad=0)
    keys = [
        Line2D([],[], color=MUTED, marker="s", mfc="white", ms=4, ls="", label="Before probe"),
        Line2D([],[], color=MUTED, marker="o", ms=4, ls="", label="After probe"),
        Patch(facecolor=BROAD,label="Broad panel"), Patch(facecolor=FIXED,label="Fixed markers"),
    ]
    fig.legend(handles=keys, ncol=4, loc="upper center", bbox_to_anchor=(.57,.974),
               frameon=False, handlelength=1.05, columnspacing=1.25, fontsize=8)
    save(fig, out / "Figure_4", vertical_padding=(.10, .08))


def draw_attribution(source, results, out):
    budgets = defaultdict(list)
    for r in results["budget_gene_witness.csv"]:
        k = int(r["minimum_peers"])
        if k:
            budgets[r["pair"], r["direction"]].append(k)
    cube = {(r["pair"],r["direction"]):r for r in results["cube_summary.csv"]}
    g = next(r for r in source["worked"] if r["gene"] == "429")
    wr = next(r for r in results["budget_gene_witness.csv"]
              if r["pair"]=="cortex_HC3_LIBD" and r["gene"]=="429")
    assert int(wr["minimum_peers"]) > 0
    x0,x1,g0,g1 = map(float, [g["p0"],g["p1"],g["gate0"],g["gate1"]])
    fig = plt.figure(figsize=(6.34,4.55))
    spec=fig.add_gridspec(2,2,left=.213,right=.947,top=.868,bottom=.123,
                          height_ratios=[1.67,1],wspace=.43,hspace=.84)
    ax=fig.add_subplot(spec[0,0]); bx=fig.add_subplot(spec[0,1])
    cx=fig.add_subplot(spec[1,:])
    tt=np.arange(6)[::-1]
    rowlabels=[label for _,_,label in PAIR]
    heading(ax,"A","Peer replacements")
    heading(bx,"B","Components needed")
    for j,(pair,move,_) in enumerate(PAIR):
        key=(pair,move)
        q1,med,q3=np.quantile(budgets[key],[.25,.5,.75])
        col = FIXED if move=="loss" else ORTH
        ax.hlines(tt[j],q1,q3,color=col,lw=1.45)
        ax.scatter(med,tt[j],s=27,color=col,marker=("o" if move=="loss" else "s"),zorder=3)
        total=int(cube[key]["genes"])
        start=0
        for k,c in zip(("one_part_suffices","two_minimum","all_three_needed"),PART):
            f=100*int(cube[key][k])/total
            bx.barh(tt[j],f,left=start,height=.52,color=c,linewidth=0)
            start += f
        bx.text(102,tt[j],f"{total:,}",va="center",fontsize=7.3,color=MUTED)
    ax.set(xscale="log",xlim=(10,1200),xticks=[10,100,1000],yticks=tt,ylim=(-.55,5.6),
           yticklabels=rowlabels,xlabel="Minimum other genes")
    ax.set_xticklabels(["10","100","1,000"])
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y",labelsize=8)
    ax.xaxis.grid(color=GRID,lw=.75)
    bx.set(xlim=(0,122),ylim=(-.55,5.6),yticks=[],xticks=[0,25,50,75,100],
           xlabel="Crossings in that direction (%)")
    bx.spines["left"].set_visible(False)
    bx.xaxis.grid(color=GRID,lw=.75,zorder=0)
    fig.legend(handles=[Patch(facecolor=c,label=nm) for c,nm in zip(PART,("1 component","2 components","3 components"))],
               ncol=3,loc="upper center",bbox_to_anchor=(.70,.981),frameon=False,fontsize=7.1,
               handletextpad=.33,columnspacing=1.1,handlelength=.9)
    heading(cx,"C","ASCL1: cortical discovery loss")
    cx.axvspan(g1,g0,color="#E4EEF2",zorder=0)
    for x,nm in ((g1,"MRN cutoff"),(g0,"TMM cutoff")):
        cx.vlines(x,-.12,1.30,color=MUTED,lw=.9,ls=(0,(3,2)),zorder=1)
        cx.text(x,1.36,nm,ha="center",va="bottom",fontsize=7.4,color=MUTED)
    for x,u,m,c in [(x0,1.0,"o",FIXED),(x1,.29,"s",BROAD)]:
        cx.scatter(x,u,s=30,marker=m,color=c,zorder=4)
        cx.text(x+.000062,u,f"{x:.5f}",va="center",ha="left",fontsize=7.6,color=c)
    cx.set(xlim=(.00592,.0089),ylim=(-.12,1.66),xticks=[.006,.007,.008],yticks=[1.0,.29],
           yticklabels=["TMM raw p","MRN raw p"],xlabel="Raw p value or conditional BH cutoff")
    cx.spines["left"].set_visible(False)
    save(fig,out/"Figure_3",vertical_padding=(.10,.12))


def draw_paired_direction(results,out):
    rows = results["direction_paired_contrasts.csv"]
    get={(r["geometry"],r["scenario"],r["dose"]):r for r in rows}
    keys=("TMM_binary","MRN_binary","TMM_orthogonalized","MRN_orthogonalized")
    names=("TMM, binary","MRN, binary","TMM, orthogonalized","MRN, orthogonalized")
    fig,axes=plt.subplots(1,2,figsize=(6.3,2.55))
    fig.subplots_adjust(left=.246,right=.978,top=.785,bottom=.24,wspace=.44)
    for ax,sc,letter,title in zip(axes,("null","sparse"),("A","B"),("Global null","Sparse alternatives")):
        heading(ax,letter,title)
        for j,k in enumerate(keys):
            for z,dose in enumerate(("low","high")):
                r = get[k,sc,dose]
                m,l,h = (100*float(r[f]) for f in ("difference","lo","hi"))
                ax.errorbar(m,3-j+(.126 if z==0 else -.126),xerr=[[m-l],[h-m]],fmt=("o" if z==0 else "s"),
                            color=(FIXED if z==0 else BROAD),ms=4,lw=1.05,capsize=2.1)
        ax.set(xlim=(0,102),ylim=(-.42,3.46),xticks=[0,25,50,75,100],yticks=[3,2,1,0],
               yticklabels=names if letter=="A" else [],xlabel="Aligned minus orthogonal FDR (pp)")
        ax.spines["left"].set_visible(False)
        ax.xaxis.grid(color=GRID,lw=.75)
    fig.legend(handles=[
        Line2D([],[],marker="o",ls="",color=FIXED,label="25% of feasible amplitude"),
        Line2D([],[],marker="s",ls="",color=BROAD,label="75% of feasible amplitude"),
    ],loc="upper center",ncol=2,frameon=False,bbox_to_anchor=(.64,1.0),fontsize=7.6,columnspacing=1.3)
    save(fig,out/"Figure_S3")


def draw_angle(results,out):
    tab=results["angle_summary.csv"]
    fig,axes=plt.subplots(1,2,figsize=(6.3,2.85))
    fig.subplots_adjust(left=.12,right=.973,bottom=.205,top=.75,wspace=.55)
    cols=("#779CB3","#2C766A","#BC5743")
    for ax,scenario,letter,title in zip(axes,("null","sparse"),"AB",("Global null","Sparse effects")):
        heading(ax,letter,title)
        for dose,col,marker in zip((.05,.10,.25),cols,"os^"):
            rs=sorted([r for r in tab if r["scenario"]==scenario and float(r["dose"])==dose],
                      key=lambda r:float(r["angle"]))
            angle=[float(q["angle"]) for q in rs]
            val=[100*float(q["fdr"]) for q in rs]
            se=[196*float(q["fdr_mcse"]) for q in rs]
            ax.errorbar(angle,val,yerr=se,fmt=marker+"-",color=col,lw=1.2,ms=4.0,capsize=2)
        ax.axhline(5,color=MUTED,ls=(0,(3,3)),lw=.8)
        ax.set(xticks=[0,22.5,45,67.5,90],xticklabels=["0","22.5","45","67.5","90"],
               xlim=(-4,94),ylim=(-1,100 if letter=="A" else 40),
               xlabel="Angle from exposure (degrees)",ylabel="False discovery rate (%)")
        ax.yaxis.grid(color=GRID,lw=.7)
    doses=(.05,.10,.25)
    values=[np.array([float(v["rmse"]) for v in tab if float(v["dose"])==d]) for d in doses]
    if any(not len(v) or not np.allclose(v,v[0],rtol=1e-9) for v in values):raise ValueError("RMSE differs across angles at fixed amplitude")
    fig.legend(handles=[Line2D([],[],color=c,marker=m,ms=4,label=f"RMSE {a:.5f}")
                        for c,m,a in zip(cols,"os^",(v[0] for v in values))],
               loc="upper center",bbox_to_anchor=(.53,.988),frameon=False,ncol=3,fontsize=7.5)
    save(fig,out/"Figure_S4")
