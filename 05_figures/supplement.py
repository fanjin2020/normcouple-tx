"""Supplementary panels drawn from quantitative tables; intervals retain their stated units."""
import matplotlib.pyplot as plt
import numpy as np

def save(f,out,n):
    f.savefig(out/(n+".pdf"),metadata={"CreationDate":None,"ModDate":None});f.savefig(out/(n+".png"),dpi=300);plt.close(f)

def power(rows,out):
    f,axes=plt.subplots(1,2,figsize=(7.3,3.5),sharey=True)
    for ax,ref in zip(axes,("LIBD","SEAAD")):
        for method,color,label in [("tmm","#007976","TMM"),("marker_matched","#a64231","MRN")]:
            r=[v for v in rows if (v["reference_source"],v["target_source"],v["method"],v["metric"],v["rule"])==(ref,ref,method,"power","full_six")]
            d={"up01":.1,"up025":.25,"up05":.5};r=sorted((v for v in r if v["condition"] in d),key=lambda v:d[v["condition"]])
            if len(r)!=3:raise ValueError("Expected three effect levels")
            x=[d[v["condition"]] for v in r];y=np.array([float(v["mean"]) for v in r])
            ax.plot(x,y,"o-",color=color,label=label);ax.vlines(x,[float(v["low"]) for v in r],[float(v["high"]) for v in r],color=color)
        ax.set(title=ref.replace("SEAAD","SEA-AD"),xlabel="Direct effect",ylim=(0,1.05));ax.legend(frameon=False)
    axes[0].set_ylabel("Power");f.subplots_adjust(left=.10,right=.97,bottom=.19,top=.86,wspace=.23);save(f,out,"Figure_S1")

def scatter(rows,out):
    import matplotlib as mpl
    f,ax=plt.subplots(1,2,figsize=(8.5,3.8),sharey=True);all_rmse=[float(r["rmse"]) for r in rows];norm=mpl.colors.Normalize(min(all_rmse),max(all_rmse));cmap=mpl.colormaps["viridis"]
    for a,d in zip(ax,("Astro","Micro")):
        sub=[r for r in rows if r["direction"]==d]
        for key in sorted({(r["benchmark"],r["method"]) for r in sub}):
            group=[r for r in sub if (r["benchmark"],r["method"])==key]
            x=[float(v["axis_norm"]) for v in group];y=[100*float(v["fdr"]) for v in group]
            a.plot(x,y,color="#999999",lw=.8,zorder=0)
            for xx,yy,v in zip(x,y,group):
                a.vlines(xx,100*float(v["fdr_lo"]),100*float(v["fdr_hi"]),color="#8e8e8e",lw=.7)
                a.scatter(xx,yy,c=[cmap(norm(float(v["rmse"])))],marker="D" if key[1]=="oracle" else "o",s=27)
        a.axhline(5,ls="--",lw=.7,color="#656565");a.set(title=d,xlabel="Exposure-aligned error norm")
    ax[0].set_ylabel("Empirical FDR (%)")
    f.subplots_adjust(left=.09,right=.83,bottom=.20,top=.87,wspace=.22)
    f.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cmap),cax=f.add_axes([.87,.22,.016,.58]),label="RNA-fraction RMSE")
    save(f,out,"Figure_S2")

def controls(rows,out):
    f,axes=plt.subplots(2,2,figsize=(10.4,7.8));colors=["#126a79","#ab4a32","#748043","#565d94"]
    for ax,(probe,metric,effect) in zip(axes.flat,[(p,m,e) for m,e in [("fdp",0.),("power",.5)] for p in ("test_counts","marker_counts")]):
        sub=[r for r in rows if r["probe"]==probe and r["metric"]==metric and float(r["effect"])==effect]
        pairs=sorted({(v["reference_source"],v["target_source"]) for v in sub})
        methods=sorted({v["method"] for v in sub})
        for i,key in enumerate(pairs):
            for j,m in enumerate(methods):
                u=[v for v in sub if (v["reference_source"],v["target_source"],v["method"])==(*key,m)]
                if len(u)!=1:raise ValueError("Incomplete probe table")
                r=u[0];y=i+(j-(len(methods)-1)/2)*.145;color=colors[j%4]
                ax.hlines(y,100*float(r["conditional_mc_low"]),100*float(r["conditional_mc_high"]),color=color,lw=1)
                ax.scatter(100*float(r["donor_equal_change"]),y,s=20,color=color,label=m if i==0 else None)
        ax.axvline(0,lw=.8,color="#888");ax.set(yticks=range(len(pairs)),yticklabels=[a+" / "+b for a,b in pairs],xlabel=("FDR" if metric=="fdp" else "Power")+" change (pp)",title=probe.replace("_"," "))
    handles,names=axes[0,0].get_legend_handles_labels();f.legend(handles,names,loc="upper center",ncol=4,frameon=False,fontsize=7)
    f.subplots_adjust(left=.16,right=.97,bottom=.10,top=.87,hspace=.58,wspace=.62);save(f,out,"Figure_S5")
