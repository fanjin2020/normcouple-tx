"""Render the three measured PBMC contrasts from primary tables, without fitted proxies."""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter


NAVY="#273847"; MUTED="#4b5d64"; TEAL="#007976"; RED="#aa4e35"; GRAY="#516a81"

@matplotlib.rc_context()
def draw(comp, intervals, eff, out):
    comp=[r for r in comp if (r["scale"],r["covariates"])==("EPIC_yields","sex")]
    intra={r["metric"]:r for r in intervals}
    raw=np.array([[float(r[k]) for k in ("beta_T","beta_M","beta_F")] for r in eff]);assert len(raw)>0
    labels=["TMM vs MRN","TMM vs flow","MRN vs flow"];cols=[GRAY,TEAL,RED]
    keys=["MRN_minus_TMM","TMM_minus_flow","MRN_minus_flow"]
    met=["median_RNA_pair","median_TMM_flow","median_MRN_flow"]
    med=np.array([np.median(abs(raw[:,i]-raw[:,j])) for i,j in [(0,1),(0,2),(1,2)]])
    assert np.allclose(med,[float(intra[k]["observed"]) for k in met],rtol=3e-13,atol=1e-15)
    def one(k,m):
        rr=[u for u in comp if (u["contrast"],u["metric"])==(k,m)]
        assert len(rr)==1 and int(rr[0]["donors"])>0 and int(rr[0]["bootstrap"])>0
        return np.array([float(rr[0][a])*100 for a in ("estimate","lo","hi")])
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"pdf.fonttype":42,"axes.labelcolor":NAVY,
                         "xtick.color":MUTED,"ytick.color":NAVY,"text.color":NAVY,"axes.spines.top":False,
                         "axes.spines.right":False,"axes.spines.left":False,"axes.edgecolor":"#a5b0b2"})
    fig=plt.figure(figsize=(8.15,6.0));grid=fig.add_gridspec(2,2,left=.177,right=.953,top=.87,bottom=.12,
             height_ratios=[1,1.13],wspace=.65,hspace=.95)
    a=fig.add_subplot(grid[0,0]);b=fig.add_subplot(grid[0,1]);c=fig.add_subplot(grid[1,:])
    def axes(ax):
        ax.grid(axis="x",color="#e3e9e8",linewidth=.7);ax.set_axisbelow(True);ax.tick_params(axis="y",length=0,pad=5)
    def title(ax,letter,name):
        ax.set_title(letter+"   "+name,loc="left",fontweight="bold",fontsize=10.8,pad=12)
    def interval(ax,x,l,u,y,col,m="o"):
        ax.plot([l,u],[y,y],color=col,lw=1.65,solid_capstyle="butt",zorder=2)
        ax.scatter(x,y,s=38,c=col,marker=m,zorder=3,edgecolors="white",linewidths=.6)
    for ax in (a,b,c):axes(ax)
    for j in range(3):
        y=2-j
        interval(a,*one(keys[j],"axis_norm"),y,cols[j])
        rr=intra[met[j]];interval(b,*[float(rr[k]) for k in ("observed","lower","upper")],y,cols[j])
    for ax in (a,b):
        ax.set_yticks([2,1,0],labels);ax.set_ylim(-.6,2.65)
    title(a,"A","Age-aligned fraction difference")
    title(b,"B","Gene age-slope difference")
    a.set_xlim(0,2.5);a.set_xticks([0,.5,1.,1.5,2.,2.5]);a.set_xlabel("Norm (percentage points per decade)")
    b.set_xlim(0,.023);b.set_xticks([0,.005,.01,.015,.02]);b.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    b.set_xlabel("Median absolute difference\n(log\N{SUBSCRIPT TWO}-expression units per decade)")
    names=["B-cells","CD4","CD8","NK","Monocytes"]
    lookup={n.lower():n for n in {u["metric"] for u in comp}}
    for j,n in enumerate(names):
        k=lookup.get(n.lower()) or next(v for k,v in lookup.items() if (n=="NK" and k.startswith("nk")) or (n=="Monocytes" and k.startswith("mono")))
        for offset,col,mark,pair in [(.12,TEAL,"o",keys[1]),(-.12,RED,"s",keys[2])]:
            interval(c,*one(pair,k),4-j+offset,col,mark)
    c.set_yticks([4,3,2,1,0],["B cells","CD4 T cells","CD8 T cells","NK cells","Monocytes"])
    c.set_xlabel("RNA minus flow, sex-adjusted age slope (percentage points per decade)")
    c.axvline(0,color=NAVY,lw=.8,ls="--",zorder=1);c.set_ylim(-.6,4.7)
    title(c,"C","Signed cell-class differences")
    handles=[plt.Line2D([],[],ls="",marker=m,color=color,label=label,markersize=5.4) for m,color,label in
             [("o",TEAL,"TMM minus flow"),("s",RED,"MRN minus flow")]]
    c.legend(handles=handles,frameon=False,ncol=2,loc="lower right",bbox_to_anchor=(1,1.025),fontsize=8)
    fig.text(.177,.951,"Paired flow cytometry and RNA estimates",fontsize=15,fontweight="bold")
    fig.text(.177,.915,f"{int(comp[0]['donors']):,} donors   |   {len(names)} cell classes   |   {len(raw):,} non-marker genes",fontsize=9.5,color=MUTED)
    fig.savefig(out/"Figure_5.pdf",metadata={"CreationDate":None,"ModDate":None});fig.savefig(out/"Figure_5.png",dpi=320);plt.close(fig)
