"""Endpoint membership, path classification and the location of grid witnesses."""
from collections import Counter
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
from style import ALPHA, BLUE, EDGE, FOAM, GRID, INK, MUTED, ORANGE, TEAL, guides, one, read, save, text, title, write


def classes(rows):
    keys=[r["gene"] for r in rows]
    if not rows or len(set(keys)) != len(keys):
        raise ValueError("Duplicate or empty gene family")
    a,b,c = (np.array([r[k] for r in rows]) for k in ("endpoint_A","endpoint_B","class"))
    if not (set(a) | set(b)) <= {"0","1"}: raise ValueError("Invalid endpoint calls")
    a,b = a=="1",b=="1"
    if (not set(c) <= {"witnessed","never_selected","always_selected","unresolved"}
        or np.any((a!=b)&(c!="witnessed")) or np.any((c=="always_selected")&(~a|~b))
        or np.any((c=="never_selected")&(a|b))):
        raise ValueError("Endpoint and path classifications disagree")
    return keys,a,b,c


def witnesses(bits,genes,a,b,c,points=101):
    """First observed disagreement, not a root or the true first crossing time."""
    w=(len(genes)+7)//8
    packed=np.fromfile(bits,dtype=np.uint8)
    if not 2<=points<=201 or len(packed)!=201*w or (201-1)%(points-1):
        raise ValueError("Unexpected grid dimensions")
    grid=np.unpackbits(packed.reshape(201,w),axis=1,count=len(genes),bitorder="little")[::200//(points-1)].astype(bool)
    if not np.array_equal(grid[0],a) or not np.array_equal(grid[-1],b):
        raise ValueError("Packed grid and per-gene endpoint rows are not aligned")
    diff=grid!=a
    has=diff.any(axis=0)
    if np.any(has & (c!="witnessed")): raise ValueError("Grid contradicts path classification")
    return np.where(has,diff.argmax(axis=0),-1)


def flows(ax,a,b,c):
    nodes=("loss","gain","entry","exit")
    counts=Counter((bool(i),("loss" if i else "gain") if i!=j else ("exit" if i else "entry"),bool(j))
                   for i,k,j in zip(a,c,b,strict=True) if k=="witnessed")
    keys=sorted(counts,key=lambda x:(not x[0],nodes.index(x[1]),not x[2]))
    m=sum(counts.values())
    palettes={"loss":"#668698","gain":"#5a9e94","entry":ORANGE,"exit":"#786780"}
    def colour(key):
        i,k,j=key
        return palettes[k]
    limits=[]
    orders=((0,[True,False]),(1,nodes),(2,[True,False]))
    max_groups=max(len({rec[dim] for rec in keys}) for dim,_ in orders)
    ink_height=1-.028*(max_groups-1)
    for dim,order in orders:
        groups=[k for k in order if any(rec[dim]==k for rec in keys)]
        gap=(1-ink_height)/(len(groups)-1) if len(groups)>1 else 0.
        top=1. if len(groups)>1 else .5+ink_height/2
        blocks={}
        for name in groups:
            sub=[rec for rec in keys if rec[dim]==name]
            for rec in sub:
                h=counts[rec]*ink_height/m
                blocks[rec]=(top-h,top)
                top-=h
            top-=gap
        limits.append(blocks)
    x=np.linspace(0,1,100); w=x*x*(3-2*x)
    for j in (0,1):
        for k in keys:
            lo,hi=limits[j][k]; end,top=limits[j+1][k]
            ax.fill_between(x+j,(1-w)*lo+w*end,(1-w)*hi+w*top,color=colour(k),lw=0)
    for j,blocks in enumerate(limits):
        for k,(lo,hi) in blocks.items(): ax.plot([j,j],[lo,hi],color=colour(k),lw=2.3,solid_capstyle="butt")
    ax.set(xlim=(-.025,2.025),ylim=(-.03,1.05));ax.axis("off")
    exit_key=(True,"exit",True)
    if counts[exit_key]:
        n=counts[exit_key]
        lo,hi=limits[1][exit_key]
        ax.annotate(f"Hidden exit{'s' if n!=1 else ''} ({n:,})",xy=(1,(lo+hi)/2),
                    xytext=(.63,-.13),textcoords="axes fraction",annotation_clip=False,
                    va="center",color=colour(exit_key),fontsize=6.8,
                    arrowprops=dict(arrowstyle="-",color=colour(exit_key),lw=.7))
    return counts


def draw(base,traj,out):
    path=base/"paths"
    lin=classes(read(path/"linear/gene_classes.csv.gz"))
    log=classes(read(path/"logratio/gene_classes.csv.gz"))
    ids,a,b,c=lin
    assert ids==log[0] and np.array_equal(a,log[1]) and np.array_equal(b,log[2])
    first=witnesses(path/"linear_grid201.bits",*lin)
    grid=one(read(path/"grid.csv"),path="linear",points=101)
    assert [int(grid[k]) for k in ("family","baseline","end","witnessed")]==[len(ids),int(a.sum()),int(b.sum()),int((first>=0).sum())]
    stat=one(read(path/"logratio/path_totals.csv"),path="logratio")
    lclass=log[3]
    entry=int(((~a)&(~b)&(lclass=="witnessed")).sum());ex=int((a&b&(lclass=="witnessed")).sum())
    assert [entry,ex]==[int(stat["hidden_entries"]),int(stat["hidden_exits"])]
    data=out/"source_data"
    write(data/"path_membership.csv",("gene","TMM","MRN","linear_class","logratio_class","first_linear_grid_difference_t"),
          ((gene,int(i),int(j),k,l,"" if g<0 else g/100) for gene,i,j,k,l,g in zip(ids,a,b,c,lclass,first,strict=True)))
    f=plt.figure(figsize=(7.3,4.75))
    title(f,.074,.925,"A",r"$\mathit{MEA1}$ crosses the 5% threshold")
    title(f,.515,.925,"B","All genes on the log-ratio path")
    aa=f.add_axes([.108,.565,.324,.278]);t,q,low=traj[:3]
    aa.axhspan(min(q)-.005,ALPHA,color=FOAM,alpha=.65)
    aa.axhline(ALPHA,ls=(0,(3,3)),lw=.8,color=ORANGE)
    aa.plot(t,q,color=BLUE,lw=1.25);aa.scatter(t[::5],q[::5],s=5,color=BLUE)
    aa.scatter(t[[0,-1]],q[[0,-1]],color="white",edgecolor=BLUE,zorder=4,s=24)
    aa.scatter(t[low],q[low],color=TEAL,zorder=4,s=24)
    aa.annotate(f"{q[low]:.4f} at {t[low]:.2f}",(t[low],q[low]),xytext=(.20,.061),fontsize=7.5,color=TEAL,
                arrowprops=dict(arrowstyle="-",lw=.7,color=TEAL))
    aa.text(.98,.052,"5% BH",fontsize=7,ha="right",color=ORANGE)
    aa.set(xticks=[0,.5,1],xticklabels=["TMM","0.5","MRN"],ylabel=r"Full-family BH $q$",xlabel="Linear path position",ylim=(min(q)-.006,max(q)+.008))
    guides(aa,"y")
    ns=[int((lclass==s).sum()) for s in ("always_selected","never_selected","witnessed","unresolved")]
    mini=f.add_axes([.533,.806,.407,.022]);left=0
    for value,col in zip(ns,(TEAL,"#dce5e8",ORANGE,MUTED)):
        mini.barh(0,value/len(a),left=left,height=1,color=col);left+=value/len(a)
    mini.set(xlim=(0,1),ylim=(-.5,.5));mini.axis("off")
    text(f,.532,.861,f"{len(ids):,} tested: {ns[0]+ns[1]:,} stable, {ns[2]:,} switching"+(f", {ns[3]:,} unresolved" if ns[3] else ""),7.4,fontweight="bold")
    ax=f.add_axes([.535,.597,.405,.137]);streams=flows(ax,a,b,lclass)
    write(data/"logratio_flows.csv",("TMM","switch_type","MRN","genes"),
          ((int(i),k,int(j),n) for (i,k,j),n in sorted(streams.items())))
    for x,tag,align in ((.532,"TMM","left"),(.739,f"{ns[2]:,} switching genes","center"),(.946,"MRN","right")):
        text(f,x,.765,tag,7.2,ha=align,color=MUTED)
    metrics={k:v for (_,k,_),v in streams.items()}
    f.legend(handles=[Patch(color=s,label=f"{v} ({metrics.get(k,0):,})") for k,s,v in
             (("loss","#668698","Endpoint loss"),("gain","#5a9e94","Endpoint gain"),
              ("entry",ORANGE,"Hidden entry"))],
             loc="upper left",bbox_to_anchor=(.524,.548),ncol=2,fontsize=6.8,columnspacing=1,handlelength=1)
    title(f,.074,.392,"C","Where the linear grid first observed a different decision")
    h=f.add_axes([.111,.143,.815,.178]);seen=first>=0
    n=[np.bincount((first[mask]-1)//10,minlength=10) for mask in (seen&(a!=b),seen&(a==b))]
    x=(np.arange(10)+.5)/10
    for v,bot,col in ((n[0],np.zeros(10),BLUE),(n[1],n[0],ORANGE)):
        h.bar(x,v,width=.081,bottom=bot,color=col)
    h.set(xlim=(0,1),xticks=[0,.25,.5,.75,1],xlabel=r"Position $t$ at first grid disagreement with TMM",ylabel="Genes")
    guides(h,"y")
    f.legend(handles=[Patch(color=col,label=f"{lab} ({sum(v):,})") for col,lab,v in
              ((BLUE,"Different endpoints",n[0]),(ORANGE,"Matching endpoints",n[1]))],loc="center right",
              bbox_to_anchor=(.932,.346),fontsize=6.7,ncol=2,columnspacing=1.2)
    write(data/"first_witness_bins.csv",("left_open","right_closed","different_endpoints","matching_endpoints"),
          ((i/10,(i+1)/10,int(u),int(v)) for i,(u,v) in enumerate(zip(*n,strict=True))))
    save(f,out,"Figure_2","Cortical gene selection along two declared composition paths")
