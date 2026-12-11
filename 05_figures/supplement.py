"""Supplementary graphics retain the original statistical summaries and interval types."""
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from style import BLUE, EDGE, GRID, MUTED, ORANGE, TEAL, guides, one, save, title


def key(col,marker,label):
    return Line2D([],[],ls="",marker=marker,ms=4.3,mfc="white" if marker=="s" else col,mec=col,label=label)


def pair_axes(height=3.2,**kwargs):
    return plt.subplots(1,2,figsize=(7.3,height),**kwargs)


def power(rows,out):
    f,axes=pair_axes(4.42,sharey=True)
    f.subplots_adjust(left=.114,right=.949,top=.78,bottom=.17,wspace=.25)
    levels=(("up01",.1),("up025",.25),("up05",.5))
    for ax,ref,l in zip(axes,("LIBD","SEAAD"),"AB"):
        for method,col,marker in (("tmm",TEAL,"o"),("marker_matched",ORANGE,"s")):
            vals=[]
            for cond,effect in levels:
                r=one(rows,reference_source=ref,target_source=ref,method=method,metric="power",rule="full_six",condition=cond)
                vals.append([100*float(r[k]) for k in ("mean","low","high")])
            mid,lo,hi=np.array(vals).T;x=[e for _,e in levels]
            ax.plot(x,mid,color=col,ls="-" if marker=="o" else "--",lw=1.2)
            ax.errorbar(x,mid,yerr=[mid-lo,hi-mid],color=col,fmt=marker,ms=4.4,mfc=col if marker=="o" else "white",capsize=2,lw=1.)
        ax.set(xticks=[e for _,e in levels],xlabel="Direct effect",ylim=(0,104))
        ax.set_title(l+"   "+ref.replace("SEAAD","SEA-AD"),loc="left");guides(ax,"y")
    axes[0].set_ylabel("Power (%)")
    f.legend(handles=[key(TEAL,"o","TMM"),key(ORANGE,"s","MRN")],loc="upper center",bbox_to_anchor=(.5,.96),ncol=2)
    save(f,out,"Figure_S1","Power at three direct effects before perturbation")


def scatter(rows,out):
    f,axes=pair_axes(4.63,sharey=True)
    f.subplots_adjust(left=.115,right=.795,bottom=.16,top=.80,wspace=.21)
    rms=np.array([float(r["rmse"]) for r in rows]);norm=mpl.colors.Normalize(rms.min(),rms.max());cmap=mpl.colormaps["viridis"]
    kind={"baseline":"s","measured_test":"o","both":"^"}
    for a,d,l in zip(axes,("Astro","Micro"),"AB"):
        sub=[r for r in rows if r["direction"]==d]
        for k in sorted({(r["benchmark"],r["method"]) for r in sub}):
            g=[r for r in sub if (r["benchmark"],r["method"])==k]
            props=[v["probe"] for v in g]
            if set(props)=={"baseline","measured_test"} and len(g)==2:
                g=sorted(g,key=lambda r:r["probe"]!="baseline")
                a.plot([float(v["axis_norm"]) for v in g],[100*float(v["fdr"]) for v in g],color="#8c9ca4",lw=1,zorder=1)
            elif props!=["both"]:raise ValueError("Missing or duplicated probe pair")
            for v in g:
                x=float(v["axis_norm"]);y=100*float(v["fdr"]);m="D" if k[1]=="oracle" else kind[v["probe"]]
                a.vlines(x,100*float(v["fdr_lo"]),100*float(v["fdr_hi"]),color="#748791",lw=.8)
                a.scatter(x,y,c=[cmap(norm(float(v["rmse"])))],marker=m,s=33,edgecolor="#334752",lw=.5,zorder=3)
        a.set_title(l+"   "+("Astrocytic" if d=="Astro" else "Microglial")+" shift",loc="left")
        a.axhline(5,color=MUTED,ls="--",lw=.7);a.set_xlabel("Exposure-aligned error norm");guides(a,"y")
    axes[0].set_ylabel("Empirical global-null FDR (%)")
    f.legend(handles=[key(BLUE,m,l) for m,l in (("s","Before"),("o","After"),("^","Both"),("D","True fractions"))],
             loc="upper center",bbox_to_anchor=(.50,.96),ncol=4,fontsize=7)
    cb=f.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cmap),cax=f.add_axes([.846,.26,.017,.40]))
    cb.solids.set_rasterized(False)
    cb.set_label("RNA-fraction RMSE",fontsize=7.5)
    save(f,out,"Figure_S2","Exposure-aligned error and empirical FDR in count mixtures")


def draw_paired_direction(rows,out):
    f,axes=pair_axes(2.93,sharey=True)
    f.subplots_adjust(left=.260,right=.953,top=.736,bottom=.24,wspace=.18)
    names=("TMM, binary","MRN, binary","TMM, orthogonalized","MRN, orthogonalized")
    for ax,scenario,l,t in zip(axes,("null","sparse"),"AB",("Global null","Sparse effects")):
        for j,k in enumerate(("TMM_binary","MRN_binary","TMM_orthogonalized","MRN_orthogonalized")):
            for dose,col,dy,m in (("low",TEAL,.13,"o"),("high",ORANGE,-.13,"s")):
                v=one(rows,geometry=k,scenario=scenario,dose=dose)
                y=3-j+dy;mid,lo,hi=[100*float(v[k]) for k in ("difference","lo","hi")]
                ax.hlines(y,lo,hi,color=col,lw=1.3)
                ax.plot(mid,y,marker=m,ms=4,mfc=col if m=="o" else "white",color=col)
        ax.set(yticks=[3,2,1,0],yticklabels=names,ylim=(-.5,3.5),xlim=(0,103),xticks=[0,25,50,75,100],xlabel="FDR difference (percentage points)")
        ax.set_title(l+"   "+t,loc="left");ax.spines["left"].set_visible(False);ax.tick_params(axis="y",length=0);guides(ax)
    f.legend(handles=[key(TEAL,"o","25% of feasible amplitude"),key(ORANGE,"s","75% of feasible amplitude")],
             loc="upper center",bbox_to_anchor=(.55,.98),ncol=2,fontsize=7)
    save(f,out,"Figure_S3","Paired FDR difference: aligned minus orthogonal")


def draw_angle(rows,out):
    f,axes=pair_axes(3.31)
    f.subplots_adjust(left=.115,right=.965,top=.76,bottom=.22,wspace=.37)
    doses=sorted({float(r["dose"]) for r in rows if float(r["dose"])>0});palette=(BLUE,TEAL,ORANGE)
    if len(doses)!=len(palette):raise ValueError("Unexpected number of angle-scan doses")
    legs=[]
    for j,dose in enumerate(doses):
        v=[float(r["rmse"]) for r in rows if float(r["dose"])==dose]
        if not np.allclose(v,v[0],rtol=1e-10):raise ValueError("RMSE differs across angles")
        legs.append(key(palette[j],"os^"[j],f"RMSE {v[0]:.5f}"))
    for ax,scenario,l,t in zip(axes,("null","sparse"),"AB",("Global null","Sparse effects")):
        for j,dose in enumerate(doses):
            g=sorted((r for r in rows if r["scenario"]==scenario and float(r["dose"])==dose),key=lambda r:float(r["angle"]))
            a=[float(r["angle"]) for r in g];y=[100*float(r["fdr"]) for r in g]
            ax.errorbar(a,y,yerr=[196*float(r["fdr_mcse"]) for r in g],color=palette[j],fmt="os^"[j],
                        ls=["-","--",":"][j],mfc="white" if j==1 else palette[j],ms=4,capsize=1.7,lw=1.)
        ax.axhline(5,ls=(0,(3,2)),lw=.7,color=MUTED)
        ax.set(xticks=a,xticklabels=[f"{v:g}" for v in a],xlabel="Angle from exposure (degrees)",ylabel="FDR (%)")
        ax.set_title(l+"   "+t,loc="left");guides(ax,"y")
    f.legend(handles=legs,loc="upper center",bbox_to_anchor=(.53,.965),ncol=3,fontsize=7.2)
    save(f,out,"Figure_S4","Simulated FDR at five angles and three fixed RMSEs")


def controls(rows,out):
    f,axes=plt.subplots(2,2,figsize=(7.3,5.7))
    f.subplots_adjust(left=.213,right=.965,top=.845,bottom=.13,hspace=.76,wspace=.35)
    methods=(("dtangle_tmm","dtangle, TMM",BLUE,"o"),("dtangle_marker","dtangle, MRN",TEAL,"s"),
             ("music_marker","MuSiC, markers",ORANGE,"^"),("linear_svr_marker","SVR, markers","#77678c","D"))
    for idx,(ax,(probe,metric,effect)) in enumerate(zip(axes.flat,[(p,m,e) for m,e in (("fdp",0.),("power",.5)) for p in ("test_counts","marker_counts")])):
        sub=[r for r in rows if r["probe"]==probe and r["metric"]==metric and float(r["effect"])==effect]
        pairs=sorted({(v["reference_source"],v["target_source"]) for v in sub});assert len(pairs)==4
        for i,(ref,target) in enumerate(pairs):
            for j,(method,label,col,mk) in enumerate(methods):
                r=one(sub,reference_source=ref,target_source=target,method=method)
                v,lo,hi=[100*float(r[c]) for c in ("donor_equal_change","conditional_mc_low","conditional_mc_high")]
                y=3-i+(j-1.5)*.145;ax.hlines(y,lo,hi,color=col,lw=1)
                ax.plot(v,y,marker=mk,ms=3.3,color=col,mfc=col if mk!="s" else "white")
        ax.axvline(0,color=MUTED,lw=.7,ls=(0,(3,2)))
        labels=[a.replace("SEAAD","SEA-AD")+" / "+("external" if b=="GSE174367" else "internal") for a,b in pairs]
        ax.set(yticks=[3,2,1,0],yticklabels=labels if idx%2==0 else [],xlabel=("FDR" if metric=="fdp" else "Power")+" change (percentage points)")
        ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(4))
        ax.set_title("ABCD"[idx]+"   "+("Tested-gene probe" if probe=="test_counts" else "Marker probe"),loc="left")
        ax.tick_params(axis="y",labelsize=6.7,length=0);ax.spines["left"].set_visible(False);guides(ax)
    f.legend(handles=[key(c,m,s) for _,s,c,m in methods],loc="upper center",bbox_to_anchor=(.515,.966),ncol=4,fontsize=6.8,columnspacing=1.)
    save(f,out,"Figure_S5","Paired input probes: FDR and power across four workflows")
