"""Matched external flow measurements: composition and per-gene age slopes."""
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
from style import BLUE, EDGE, GRID, INK, MUTED, ORANGE, TEAL, guides, one, save, text, title, write


def draw(comp,intervals,eff,out):
    comp=[r for r in comp if (r["scale"],r["covariates"])==("EPIC_yields","sex")]
    ids=[r["ensembl"] for r in eff]
    raw=np.array([[float(r[k]) for k in ("beta_T","beta_M","beta_F")] for r in eff])
    assert len(set(ids))==len(raw)>0 and np.isfinite(raw).all()
    ds={int(r["donors"]) for r in comp};bs={int(r["bootstrap"]) for r in comp}
    assert len(ds)==len(bs)==1 and min(ds)>0 and min(bs)>0
    names=["RNA pair","TMM vs flow","MRN vs flow"];cols=[BLUE,TEAL,ORANGE]
    keys=["MRN_minus_TMM","TMM_minus_flow","MRN_minus_flow"]
    metrics=["median_RNA_pair","median_TMM_flow","median_MRN_flow"]
    values=np.abs(raw[:,[0,0,1]]-raw[:,[1,2,2]]);med=np.median(values,axis=0)
    bounds=np.array([[float(one(intervals,metric=m)[k]) for k in ("observed","lower","upper")] for m in metrics])
    assert all(int(one(intervals,metric=m)["draws"])==next(iter(bs)) for m in metrics)
    assert np.allclose(med,bounds[:,0],rtol=3e-13,atol=1e-15) and np.all(bounds[:,1]<=med) and np.all(med<=bounds[:,2])
    def frac(k,m):
        r=one(comp,contrast=k,metric=m)
        a=np.array([float(r[v])*100 for v in ("estimate","lo","hi")])
        assert np.isfinite(a).all() and a[1]<=a[0]<=a[2]
        return a
    def dot(ax,z,y,col,marker="o"):
        v,l,h=z;ax.hlines(y,l,h,color=col,lw=1.5)
        ax.scatter(v,y,s=26,marker=marker,facecolor="white" if marker=="s" else col,edgecolor=col,zorder=3)
    f=plt.figure(figsize=(7.3,5.0))
    title(f,.062,.932,"A","Age-aligned composition difference")
    title(f,.520,.932,"B","Differences for individual genes")
    a=f.add_axes([.177,.595,.263,.247]);b=f.add_axes([.591,.595,.325,.247])
    for j,col in enumerate(cols):
        dot(a,frac(keys[j],"axis_norm"),2-j,col,["D","o","s"][j])
        x=np.sort(values[:,j]);y=np.arange(1,len(x)+1)/len(x)
        b.step(np.r_[0,x],np.r_[0,y],where="post",color=col,lw=1.2,ls=["-","--",":"][j],label=names[j])
        b.scatter(med[j],.5,s=20,marker=["D","o","s"][j],facecolor=col,edgecolor="white",lw=.4,zorder=3)
    a.set(yticks=[2,1,0],yticklabels=names,ylim=(-.55,2.55),xlabel="Norm (percentage points per decade)",xlim=(0,None))
    a.tick_params(axis="y",length=0);a.spines["left"].set_visible(False);guides(a)
    b.axhline(.5,color="#89999e",ls=(0,(2,2)),lw=.65,zorder=0)
    # Invertible asinh scaling displays both the near-zero slopes and the entire tail (including zeros).
    b.set_xscale("asinh",linear_width=.001);b.set_xlim(0,values.max()*1.07)
    candidates=[0,.001,.01,.1,1.];ticks=[v for v in candidates if v<=values.max()]
    b.set_xticks(ticks,["0" if v==0 else f"{v:g}" for v in ticks]);b.minorticks_off()
    b.set(ylim=(0,1.015),yticks=[0,.5,1],ylabel="Fraction of genes",xlabel="Absolute slope difference (log₂ units/decade)")
    b.legend(loc="lower right",fontsize=6.3,handlelength=1.7,labelspacing=.1)
    text(f,.525,.474,f"Median versus flow: {med[1]/med[0]:.1f}× (TMM), {med[2]/med[0]:.1f}× (MRN)",7.3,color=INK,fontweight="bold")
    title(f,.062,.395,"C","Signed differences by cell class")
    c=f.add_axes([.218,.128,.690,.197]);labels=["B cells","CD4 T cells","CD8 T cells","NK cells","Monocytes"]
    for j,name in enumerate(("B-cells","CD4","CD8","NK","Monocytes")):
        for arm,col,m,s in ((1,TEAL,"o",.13),(2,ORANGE,"s",-.13)):
            dot(c,frac(keys[arm],name),4-j+s,col,m)
    c.set(yticks=range(5),yticklabels=labels[::-1],ylim=(-.5,4.55),xlabel="RNA minus flow: signed slope difference (percentage points per decade)")
    c.axvline(0,color=MUTED,lw=.8,ls=(0,(3,2)));c.tick_params(axis="y",length=0);c.spines["left"].set_visible(False);guides(c)
    c.legend(handles=[Line2D([],[],ls="",marker=m,mfc=fc,mec=col,ms=4.4,label=s) for m,fc,col,s in
              (("o",TEAL,TEAL,"TMM minus flow"),("s","white",ORANGE,"MRN minus flow"))],
              loc="lower right",bbox_to_anchor=(1,1.02),ncol=2,fontsize=6.6,handlelength=.8,borderaxespad=0)
    write(out/"source_data/flow_gene_differences.csv",("ensembl","abs_TMM_MRN","abs_TMM_flow","abs_MRN_flow"),
          ((g,*v) for g,v in zip(ids,values,strict=True)))
    write(out/"source_data/flow_medians.csv",("comparison","median","bootstrap_low","bootstrap_high","ratio_to_RNA_pair"),
          ((s,med[j],v[1],v[2],med[j]/med[0]) for j,(s,v) in enumerate(zip(names,bounds,strict=True))))
    save(f,out,"Figure_5","Paired RNA estimates and matched flow measurements")
