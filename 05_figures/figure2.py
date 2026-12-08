import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
from matplotlib.patches import Rectangle




def draw(cr,benchmark,stats,out):
    bench = {str(r["method"]):r for r in benchmark}
    t = [float(r["t"]) for r in cr]; q = [float(r["q"]) for r in cr]
    assert len(q)>2 and t==sorted(set(t)) and len({r["gene_id"] for r in cr})==1
    trough=min(range(len(q)),key=q.__getitem__); last=len(q)-1
    total=sum(int(bench["continuous"][v]) for v in ("witnessed","confirmed_stable","unresolved"))
    ink,blue,rust,gray,light = "#202D39","#276A83","#A4402D","#485964","#DFE5E7"
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"pdf.fonttype":42,
                         "axes.spines.top":False,"axes.spines.right":False,"axes.unicode_minus":False})
    f=plt.figure(figsize=(7.52,3.47),facecolor="white")
    ax=f.add_axes((.087,.225,.356,.56)); tb=f.add_axes((.502,.175,.479,.60))
    f.text(.027,.897,"A",fontsize=13,weight="bold",color=ink)
    f.text(.087,.897,f"One gene, {len(q)} refits",fontsize=10.5,weight="bold",color=ink)
    f.text(.458,.897,"B",fontsize=13,weight="bold",color=ink)
    f.text(.512,.897,f"Path classification, {total:,} genes",fontsize=10.0,weight="bold",color=ink)
    ax.axhspan(.039,.05,color="#EAF2F3",zorder=0)
    ax.axhline(.05,color=rust,lw=.95,ls=(0,(4,3)),zorder=1)
    ax.plot(t,q,color=blue,lw=1,zorder=2)
    ax.scatter(t,q,s=3.4,color=blue,zorder=3,linewidths=0)
    ax.scatter([t[i] for i in (0,trough,last)],[q[i] for i in (0,trough,last)],s=25,
               color=[blue,rust,blue],edgecolor="white",lw=.5,zorder=4)
    for i,offset,align in [(0,(4,5),"left"),(trough,(5,-12),"left"),(last,(-4,5),"right")]:
        label=f"t = {t[i]:.2f}: {q[i]:.4f}" if i==trough else f"{q[i]:.4f}"
        ax.annotate(label,(t[i],q[i]),xytext=offset,textcoords="offset points",
                    ha=align,fontsize=8,color=rust if i==trough else ink,weight="bold")
    ax.set(xlim=(-.025,1.025),ylim=(.037,.097),xticks=[0,.5,1],yticks=[.04,.05,.07,.09])
    ax.set_xticks([0,.5,1],["0 (TMM)","0.5","1 (MRN)"])
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.set_xlabel("Position on composition path",fontsize=8.6,color=ink,labelpad=5)
    ax.set_ylabel("Full-family BH-adjusted "+r"$q$",fontsize=8.6,color=ink,labelpad=3)
    for spine in ax.spines.values(): spine.set_color(gray);spine.set_linewidth(.65)
    ax.tick_params(colors=gray,labelsize=7.8,width=.65,length=3)
    ax.text(.04,.97,r"$\it{MEA1}$ (4201)",transform=ax.transAxes,va="top",color=ink,fontsize=8.2)
    tb.set(xlim=(0,1),ylim=(0,1));tb.axis("off")
    cols=[.03,.505,.737,.96]
    for j,h in enumerate(["Method","Observed\nswitches","Stable\nthroughout","Unresolved"]):
        tb.text(cols[j],.966,h,ha="left" if j==0 else "right",va="top",fontsize=8,
                weight="bold",color=gray,linespacing=1.15)
    tb.axhline(.744,color=gray,lw=.7)
    for k,(key,lab) in enumerate([("2","Endpoints"),("21","21-point grid"),("101","101-point grid"),("continuous","Interval bounds")]):
        y=.639-.163*k
        if k==3:tb.add_patch(Rectangle((0,y-.083),1,.163,fc="#EAF2F3",ec="none"))
        rr=bench[key];cells=[lab]+[f"{int(rr[v]):,}" for v in ["witnessed","confirmed_stable","unresolved"]]
        assert sum(int(rr[v]) for v in ("witnessed","confirmed_stable","unresolved"))==total
        for j,val in enumerate(cells):
            tb.text(cols[j],y,val,ha="left" if j==0 else "right",va="center",fontsize=8.5,
                    color=blue if k==3 else ink,weight="bold" if k==3 else "normal")
        if k<3:tb.axhline(y-.083,color=light,lw=.55)
    f.text(.511,.112,f"Stable: {int(stats['always_selected']):,} always selected; {int(stats['never_selected']):,} never selected.",fontsize=7.9,color=gray)
    out.parent.mkdir(parents=True,exist_ok=True)
    f.savefig(out.with_suffix(".pdf"),metadata={"Title":"Endpoint agreement and gene selection along the composition path","Creator":"NormCouple-Tx; matplotlib","CreationDate":None,"ModDate":None})
    f.savefig(out.with_suffix(".png"),dpi=450)
    plt.close(f)
