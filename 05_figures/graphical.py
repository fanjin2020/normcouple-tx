"""Graphical abstract: two questions a comparison of endpoint lists cannot answer."""
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from style import ALPHA, BLUE, EDGE, FOAM, INK, MUTED, ORANGE, TEAL, save, text


def graphical(out,traj,component,stats,donors):
    t,q,j,_,totals=traj
    n=sum(totals);hidden=int(stats["hidden_entries"]);a,b=component["q0"],component["qw"]
    if not (q[0]>ALPHA and q[-1]>ALPHA>q[j] and a<=ALPHA<b and component["minimum"]>0):
        raise ValueError("The worked examples do not support the graphical abstract")
    f=plt.figure(figsize=(7.5,3.0))
    text(f,.045,.895,"What two discovery lists leave out",16.6,fontweight="bold")
    text(f,.046,.795,f"NormCouple-Tx  |  {donors:,} cortical donors, {n:,} genes, same expression data",8.3,color=MUTED)
    for x0,x1,y0,y1 in ((.045,.954,.728,.728),(.509,.509,.116,.681)):
        f.add_artist(Line2D([x0,x1],[y0,y1],transform=f.transFigure,color=EDGE,lw=.8))
    text(f,.047,.643,"01",9.7,color=TEAL,fontweight="bold")
    text(f,.095,.643,r"$\mathit{MEA1}$ enters between endpoints",10.2,fontweight="bold")
    text(f,.535,.643,"02",9.7,color=ORANGE,fontweight="bold")
    text(f,.584,.643,r"Peer changes reverse $\mathit{ASCL1}$'s decision",9.5,fontweight="bold")
    left=f.add_axes([.104,.293,.337,.240])
    left.axhspan(min(q)-.006,ALPHA,color=FOAM)
    left.axhline(ALPHA,ls=(0,(3,3)),lw=.8,color=ORANGE)
    left.plot(t,q,color=TEAL,lw=1.7)
    left.scatter(t[[0,-1]],q[[0,-1]],s=25,facecolor="white",edgecolor=TEAL,zorder=3)
    left.scatter(t[j],q[j],s=28,color=TEAL,zorder=3)
    left.set(xlim=(-.03,1.03),ylim=(min(q)-.006,max(q)+.006),xticks=[0,1],xticklabels=["TMM","MRN"],yticks=[.05,.09],
             ylabel=r"$\mathit{MEA1}$ $q$")
    text(f,.047,.137,f"{hidden:,} hidden entrants",9.8,color=TEAL,fontweight="bold")
    text(f,.047,.067,"Linear composition path; both endpoints excluded them.",7.5,color=MUTED)
    right=f.add_axes([.612,.291,.302,.234])
    right.axhline(ALPHA,color=ORANGE,ls=(0,(3,3)),lw=.8)
    right.scatter(0,a,s=32,color=TEAL,zorder=3)
    right.scatter(1,b,s=32,facecolor="white",edgecolor=ORANGE,linewidth=1.3,zorder=3)
    for i,z in enumerate((a,b)):
        right.text(i,z+.00045,f"{z:.5f}",ha="center",va="bottom",fontsize=7.7,fontweight="bold",
                   color=TEAL if i==0 else ORANGE)
    right.set(xticks=[0,1],xticklabels=["TMM peers",f"After {component['minimum']:,} swaps"],
              yticks=[.045,.05],ylim=(min(a,.045)-.003,max(b,.05)+.0038),
              ylabel=r"$\mathit{ASCL1}$ $q$",xlim=(-.52,1.52))
    text(f,.535,.137,f"At least {component['minimum']:,} peer replacements",9.8,color=ORANGE,fontweight="bold")
    text(f,.535,.067,rf"Target raw $p$ held at its MRN value ({component['p1']:.5f}).",7.5,color=MUTED)
    save(f,out,"Graphical_Abstract","What two discovery lists leave out")
