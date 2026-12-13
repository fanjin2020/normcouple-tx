"""Peer attribution and exposure-oriented fraction errors (main Figures 3 and 4)."""
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from style import ALPHA, BLUE, EDGE, GRID, INK, MUTED, ORANGE, TEAL, guides, one, save, text, title, write

PAIR=(("cortex_HC3_LIBD","loss","LIBD, HC3"),("cortex_HC3_SEAAD","loss","SEA-AD, HC3"),
      ("cortex_voom_LIBD","loss","LIBD, voom"),("cortex_voom_SEAAD","loss","SEA-AD, voom"),
      ("blood_HC3_all59","gain","Blood, all donors"),("blood_HC3_shared_flowcell47","gain","Blood, shared flow cell"))


def draw_attribution(parts,peers,p,out):
    f=plt.figure(figsize=(7.3,5.15))
    title(f,.058,.933,"A","Peer changes required")
    title(f,.520,.933,"B","Minimum components needed")
    ax=f.add_axes([.207,.606,.238,.23]);bx=f.add_axes([.556,.606,.355,.23])
    labels=[];collect=[]
    for j,(pair,direction,label) in enumerate(PAIR):
        group=[r for r in peers if (r["pair"],r["direction"])==(pair,direction)]
        if len(group)!=len({r["gene"] for r in group}): raise ValueError("Duplicate peer witnesses")
        budgets=[int(r["minimum_peers"]) for r in group if int(r["minimum_peers"])>0]
        lo,med,hi=np.percentile(budgets,[25,50,75]);y=5-j
        c=BLUE if direction=="loss" else TEAL
        labels.append(label)
        ax.hlines(y,lo,hi,color=c,lw=2)
        ax.scatter(med,y,s=25,color=c,marker="o" if direction=="loss" else "s",zorder=3)
        b=one(parts,pair=pair,direction=direction)
        ns=[int(b[k]) for k in ("one_part_suffices","two_minimum","all_three_needed")]
        total=int(b["genes"])
        assert len(group)==sum(ns)==total
        start=0
        for n,col in zip(ns,(BLUE,"#8cafa9",ORANGE)):
            bx.barh(y,100*n/total,left=start,height=.58,color=col)
            start+=100*n/total
        bx.text(101.7,y,f"{total:,}",va="center",fontsize=6.8)
        collect.append((pair,direction,total,len(budgets),lo,med,hi,*ns))
    ax.set(xscale="log",xticks=[10,100,1000],xticklabels=["10","100","1,000"],
           ylim=(-.6,5.6),yticks=np.arange(6)[::-1],yticklabels=labels,xlabel="Minimum peers (median and IQR)")
    bx.set(xlim=(0,120),ylim=(-.6,5.6),yticks=[],xticks=[0,50,100],xlabel="Endpoint crossings (%)")
    for a in (ax,bx): a.spines["left"].set_visible(False);guides(a)
    ax.tick_params(axis="y",length=0)
    text(f,.075,.877,"Cortical losses and whole-blood gains",7,color=MUTED)
    f.legend(handles=[Patch(color=c,label=s) for c,s in zip((BLUE,"#8cafa9",ORANGE),("One","Two","Three"))],
             loc="center",bbox_to_anchor=(.73,.875),ncol=3,fontsize=6.8,handlelength=.9,columnspacing=1.2)
    title(f,.058,.467,"C",r"$\mathit{ASCL1}$ at the two peer cutoffs")
    title(f,.520,.467,"D",f"Why the minimum is {p['minimum']:,}")
    cx=f.add_axes([.166,.172,.275,.185])
    lo,hi=sorted(p["gates"])
    cx.axvspan(lo,hi,color="#e5eff0")
    for g,col,lab in zip(p["gates"],(TEAL,ORANGE),("TMM","MRN")):
        cx.axvline(g,color=col,ls=(0,(3,2)),lw=1.)
        cx.text(g,1.02,f"{lab}\n{g:.5f}",transform=cx.get_xaxis_transform(),ha="center",color=col,fontsize=7)
    for y,x,col,marker in ((1,p["p0"],TEAL,"o"),(0,p["p1"],ORANGE,"s")):
        cx.scatter(x,y,s=26,color=col,marker=marker);cx.annotate(f"{x:.5f}",(x,y),xytext=(5,3),
                    textcoords="offset points",fontsize=7.2,color=INK)
    pad=(hi-lo)*.18
    cx.set(yticks=[1,0],yticklabels=[r"TMM $p$",r"MRN $p$"],ylim=(-.5,1.5),xlim=(lo-pad,hi+pad),
           xlabel=r"Raw $p$ or conditional BH cutoff")
    cx.xaxis.set_major_locator(mpl.ticker.MaxNLocator(4));cx.xaxis.set_major_formatter(mpl.ticker.FormatStrFormatter("%.3f"))
    cx.spines["left"].set_visible(False);cx.tick_params(axis="y",length=0)
    dx=f.add_axes([.582,.177,.354,.185])
    rank=p["ranks"];ir=p["ir"];rr=int(rank[ir]);p1=p["p1"]
    # A loss requires a negative surplus at every BH rank eligible for the target.
    left=max(0,ir-25);right=min(len(rank),ir+max(90,int(.013*len(rank))))
    sl=slice(left,right)
    first_eligible=rank[np.searchsorted(p["cut"],p1,side="left")]
    shaded=rank[left]<first_eligible
    if shaded:
        dx.axvspan(rank[left],first_eligible,color="#eef2f4",zorder=0)
    for v,col,ls,label in zip(p["margins"],(TEAL,ORANGE,"#687784"),("-","-",(0,(2,2))),
                              ("TMM peers","Witness swaps","All MRN peers")):
        dx.step(rank[sl],v[sl],where="mid",color=col,lw=1.,ls=ls,label=label)
    dx.axhline(0,color=INK,lw=.75,ls=(0,(3,2)));dx.axvline(rr,color="#8b999d",lw=.6)
    a,b=p["margins"][:2,ir]
    dx.scatter([rr,rr],[a,b],s=12,color=[TEAL,ORANGE],zorder=4)
    dx.set(xlim=(rank[left],rank[right-1]),xlabel="BH rank",ylabel="BH surplus (count minus rank)")
    dx.xaxis.set_major_locator(mpl.ticker.MaxNLocator(4,integer=True));guides(dx,"y")
    dx.legend(loc="lower center",bbox_to_anchor=(.50,1.04),ncol=3,fontsize=7.2,
              handlelength=1.25,handletextpad=.42,columnspacing=.95,borderaxespad=0)
    foot=f"At rank {rr:,}: {a:+d} before, {b:+d} after the witness swaps."
    if shaded:
        foot+="\n"+r"Shaded ranks cannot admit $\mathit{ASCL1}$."
    text(f,.55,.064,foot,7.0,color=MUTED)
    write(out/"source_data/peer_summary.csv",("pair","direction","all","positive","q1","median","q3","one","two","three"),collect)
    save(f,out,"Figure_3","Components and peer replacements behind cortical and blood BH crossings")


def draw_alignment(summary,geo,paired,angles,out):
    f=plt.figure(figsize=(7.3,5.35))
    for x,y,l,t in ((.055,.938,"A","Measured library probe"),(.550,.938,"B","Overall fraction error"),
                    (.055,.589,"C","Exposure-aligned error"),(.550,.589,"D","Matched RMSE, two doses"),
                    (.055,.293,"E","Turning the error away from exposure")):
        title(f,x,y,l,t)
    a=f.add_axes([.198,.724,.246,.141]);b=f.add_axes([.680,.724,.242,.141])
    c=f.add_axes([.198,.419,.246,.114]);d=f.add_axes([.665,.420,.253,.110])
    ordered=(("Astro","count_broad"),("Astro","count_fixed"),("Micro","count_broad"),("Micro","count_fixed"))
    def pick(direction,method,probe,metric):
        r=one(summary,direction=direction,method=method,outcome="null",probe=probe,metric=metric)
        if int(r["n_finite_donors"])!=12: raise ValueError("Unexpected number of contributing mixture donors")
        return np.array([float(r[k]) for k in ("mean","donor_low","donor_high")])
    mids=[];doses=[]
    for j,(direction,method) in enumerate(ordered):
        col=ORANGE if method=="count_broad" else TEAL
        u=100*pick(direction,method,"baseline","fdp")[0];v=100*pick(direction,method,"measured_test","fdp")[0]
        pos=3-j;a.hlines(pos,u,v,color=col,lw=1.4)
        a.scatter(v,pos,s=23,facecolor=col,edgecolor="white",lw=.4,zorder=3)
        a.scatter(u,pos,s=31,marker="s",facecolor="none",edgecolor=col,lw=1,zorder=4)
        for ax,metric in ((b,"rmse"),(c,"common_axis_error_norm")):
            m,lo,hi=pick(direction,method,"measured_test",metric)
            ax.hlines(pos,lo,hi,color=col,lw=1.45)
            ax.plot(m,pos,marker="o" if j%2==0 else "s",color=col,mfc=col if j%2==0 else "white",ms=4.5)
            mids.append((direction,method,metric,m,lo,hi))
        doses.append((direction,method,u,v))
    names=["Astro / broad","Astro / fixed","Micro / broad","Micro / fixed"]
    for ax,label in ((a,"Global-null FDR (%)"),(b,"RNA-fraction RMSE"),(c,"Exposure-aligned error norm")):
        ax.set(yticks=[3,2,1,0],yticklabels=names,ylim=(-.65,3.65),xlabel=label)
        ax.tick_params(axis="y",labelsize=6.7,length=0)
        ax.spines["left"].set_visible(False);guides(ax)
    a.axvline(100*ALPHA,ls="--",lw=.7,color=MUTED)
    a.set_xlim(left=-1)
    for ax in (b,c):ax.set_xlim(left=0)
    threshold=100*ALPHA
    old=[]
    for j,dose in enumerate(("low","high")):
        r=one(paired,geometry="TMM_binary",scenario="null",dose=dose)
        geom=[v for v in geo if v["geometry"]=="TMM_binary" and v["arm"].endswith("_"+dose)]
        vals=np.array([float(v["rmse"]) for v in geom])
        if len(vals)!=4 or not np.allclose(vals,vals[0],rtol=1e-10):raise ValueError("Unmatched directional RMSE")
        av,ov=(100*float(r[k]) for k in ("aligned_fdr","orth_fdr"))
        d.scatter(av,j+.10,color=ORANGE,s=24);d.scatter(ov,j-.10,facecolor="white",edgecolor=TEAL,marker="s",s=21)
        old.append((vals[0],av,ov))
    d.axvline(threshold,color=MUTED,lw=.7,ls="--")
    d.set(xlim=(-3,104),yticks=[0,1],yticklabels=[f"{v[0]:.5f}" for v in old],ylim=(-.7,1.7),xlabel="Global-null FDR (%)")
    guides(d);d.tick_params(axis="y",length=0,labelsize=6.7)
    text(f,.580,.546,"RMSE",6.6,color=MUTED)
    d.legend(handles=[Line2D([],[],ls="",marker=m,mfc=fc,mec=col,label=s,ms=4.1) for m,fc,col,s in
              (("o",ORANGE,ORANGE,"Aligned"),("s","white",TEAL,"Orthogonal"))],
              loc="lower right",bbox_to_anchor=(1,1.0),ncol=2,fontsize=6.1,handletextpad=.1,columnspacing=.6,borderaxespad=0)
    text(f,.058,.888,"Open square: before   /   point: after",6.5,color=MUTED)
    # Equal-radius comparisons use the measured RMSE, not the nominal dose.
    rings=[]
    for dose in sorted({float(r["dose"]) for r in angles if r["scenario"]=="null" and float(r["dose"])>0}):
        rs=sorted((r for r in angles if r["scenario"]=="null" and float(r["dose"])==dose),key=lambda r:float(r["angle"]))
        degrees=np.array([float(r["angle"]) for r in rs]);rm=np.array([float(r["rmse"]) for r in rs])
        if len(set(degrees))!=len(rs) or not np.allclose(rm,rm[0],rtol=1e-10) or not np.all((degrees>=0)&(degrees<=90)):
            raise ValueError("Angle scan is not a unique equal-RMSE comparison")
        rings.append((dose,rm[0],degrees,np.array([100*float(r["fdr"]) for r in rs])))
    assert rings and all(np.array_equal(r[2],rings[0][2]) for r in rings)
    # A true quarter circle: radius is RMSE; fill is empirical FDR. No interpolation.
    e=f.add_axes([.140,.055,.210,.189])
    e.set_aspect("equal",adjustable="box")
    maxr=max(v[1] for v in rings)
    theta=np.linspace(0,np.pi/2,91);cmap=mpl.colormaps["inferno_r"];norm=mpl.colors.Normalize(0,100)
    for ang in rings[0][2]:
        u=np.deg2rad(ang)
        e.plot([0,maxr*np.cos(u)],[0,maxr*np.sin(u)],color=GRID,lw=.5,zorder=0)
    for dose,rm,ang,fdr in rings:
        e.plot(rm*np.cos(theta),rm*np.sin(theta),color=EDGE,lw=.7,zorder=0)
        u=np.deg2rad(ang);e.scatter(rm*np.cos(u),rm*np.sin(u),c=fdr,cmap=cmap,norm=norm,s=23,edgecolors=INK,linewidths=.3,zorder=4)
    e.set(xlim=(-.07*maxr,1.1*maxr),ylim=(-.1*maxr,1.12*maxr));e.axis("off")
    e.text(1.09*maxr,0,"0° aligned",va="center",fontsize=6.6)
    e.text(-.075*maxr,maxr,"90°",va="center",ha="right",fontsize=6.5)
    e.text(.76*maxr,.77*maxr,"45°",va="bottom",ha="left",fontsize=6.2)
    end=rings[-1]
    text(f,.455,.211,f"Outer arc: {end[3][0]:.1f}% FDR at 0°; {end[3][-1]:.1f}% at 90°.",7.9,fontweight="bold")
    text(f,.485,.163,"Inner to outer RMSE: "+", ".join(f"{r[1]:.5f}" for r in rings),7,color=MUTED)
    cb=f.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cmap),cax=f.add_axes([.486,.098,.273,.017]),orientation="horizontal")
    cb.solids.set_rasterized(False)
    cb.set_ticks([0,25,50,75,100]);cb.ax.tick_params(labelsize=6.2,pad=2)
    text(f,.777,.107,"FDR (%)",6.8)
    data=out/"source_data"
    write(data/"probe_fdr.csv",("shift","method","before_pct","after_pct"),doses)
    write(data/"fraction_error.csv",("shift","method","metric","mean","lo","hi"),mids)
    write(data/"orientation_doses.csv",("rmse","aligned_FDR_pct","orthogonal_FDR_pct"),old)
    write(data/"angle_rings.csv",("dose","rmse","angle_deg","FDR_pct"),
          ((x,rm,deg,v) for x,rm,angles,values in rings for deg,v in zip(angles,values,strict=True)))
    save(f,out,"Figure_4","Overall error and direction of error have different downstream consequences")
