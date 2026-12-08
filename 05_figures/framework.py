import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch

mpl.rcParams.update({"pdf.fonttype":42,"svg.fonttype":"none","font.family":"DejaVu Sans",
 "axes.spines.top":False,"axes.spines.right":False,"axes.spines.left":False,
 "axes.spines.bottom":False,"font.size":10,"axes.labelcolor":"#253844",
 "xtick.color":"#42515a","ytick.color":"#42515a","savefig.facecolor":"white"})
DARK="#192f39"; MUTED="#4d636d"; TEAL="#00766f"; ORANGE="#a84418"; LINE="#c7d2d3"; GOLD="#feefce"

def label(f,x,y,s,size=12,**kw):
    return f.text(x,y,s,fontsize=size,va=kw.pop("va","center"),color=kw.pop("color",DARK),**kw)

def rule(f,x1,y1,x2,y2,color=LINE,lw=1):
    f.add_artist(Line2D([x1,x2],[y1,y2],transform=f.transFigure,color=color,lw=lw,clip_on=False))

def arrow(f,x1,y1,x2,y2):
    f.add_artist(FancyArrowPatch((x1,y1),(x2,y2),transform=f.transFigure,arrowstyle="-|>",
        mutation_scale=12,linewidth=1.2,color=MUTED,clip_on=False))

def save(f,work,stem):
    work.mkdir(exist_ok=True,parents=True)
    f.savefig(work/(stem+".pdf"),metadata={"Creator":"Matplotlib","Title":stem})
    f.savefig(work/(stem+".png"),dpi=320)
    f.savefig(work/(stem+".svg"))
    plt.close(f)

def framework(work):
    f=plt.figure(figsize=(8.3,4.85))
    label(f,.042,.93,"One fixed response, two questions about selection",17,fontweight="bold")
    label(f,.043,.85,"Fix expression, donors, exposure, covariates and the gene family.",11,color=MUTED)
    rule(f,.043,.802,.958,.802)
    label(f,.045,.735,"INPUT",10,color=TEAL,fontweight="bold")
    label(f,.178,.735,"Tested counts may enter the denominator or the composition fit.",11)
    label(f,.178,.665,"Change only the composition input; obtain the two fitted endpoints.",11)
    rule(f,.043,.596,.956,.596)
    arrow(f,.256,.59,.256,.535);arrow(f,.743,.59,.743,.535)
    rule(f,.504,.117,.504,.492)
    label(f,.043,.483,"A   PATH STABILITY",11,color=TEAL,fontweight="bold")
    label(f,.53,.483,"B   ENDPOINT ATTRIBUTION",11,color=ORANGE,fontweight="bold")
    label(f,.043,.396,"Do matching endpoint calls persist?",11.6,fontweight="bold")
    label(f,.53,.396,"Why did a gene enter or leave?",11.6,fontweight="bold")
    label(f,.043,.297,"Refit the full family along a declared path.\nOpposite calls witness a switch; interval\nbounds can certify an unchanged decision.",10,linespacing=1.4)
    label(f,.53,.297,"Hold the gene’s raw p value fixed and vary\nits peers, or substitute its coefficient and\nprecision to test which changes suffice.",10,linespacing=1.4)
    rule(f,.044,.192,.472,.192,TEAL,1.3);rule(f,.53,.192,.956,.192,ORANGE,1.3)
    label(f,.043,.117,"Switch  /  stable  /  unresolved",10.5,color=TEAL,fontweight="bold")
    label(f,.53,.117,"Coefficient  /  precision  /  peer cutoff",10.3,color=ORANGE,fontweight="bold")
    save(f,work,"Figure_1")
