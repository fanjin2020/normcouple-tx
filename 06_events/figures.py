"""Rebuild the submitted event figure and graphical abstract without subject data."""
from pathlib import Path
import argparse
import sys
import shutil
from check import validate
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'05_figures'))
from style import (theme,read,save,plt,np,INK,MUTED,TEAL,ORANGE,BLUE,GRID,FOAM,EDGE,text,title)


def margins(data):
    x = np.array([float(v['t']) for v in data])
    k = np.array([int(v['rank']) for v in data])
    p = np.array([[float(v[f]) for v in data] for f in ('p3735','p64145','p7171')])
    c = np.array([float(v['critical']) for v in data])
    delta = (p-c)*1.e6
    assert (np.all(delta<=0,axis=0)==(k==max(k))).all()
    return x,delta,k


def trace(fig,box,data,compact=False):
    x,y,k=margins(data)
    a,b=x[k==k.max()][[0,-1]]
    colors=[TEAL,ORANGE,BLUE]
    ax=fig.add_axes(box)
    ax.axvspan(a,b,facecolor=FOAM,alpha=.66)
    ax.axhline(0,color=INK,lw=.85,ls=(0,(3,3)))
    for t in (a,b):ax.axvline(t,color=MUTED,lw=.65,ls=':')
    for row,color,style in zip(y,colors,['-','-',(0,(4,1.6))]):
        ax.plot(x,row,color=color,lw=1.85,ls=style)
    for t,c,s in [(a,TEAL,'o'),(b,ORANGE,'s')]:
        ax.scatter([t],[0],color=c,marker=s,s=32,edgecolor='white',linewidths=.6,zorder=5)
    fs=7.5 if not compact else 8.3
    ax.text(a+.000005,1.08,'3735 enters',color=TEAL,weight='bold',fontsize=fs,va='center')
    ax.text(b-.000004,.55,'64145 exits',color=ORANGE,weight='bold',fontsize=fs,va='center',ha='right')
    ax.text(.033307,-1.23,'7171 follows',color=BLUE,weight='bold',fontsize=fs)
    ax.plot([.033325,.033325],[-.86,-.55],color=BLUE,lw=.65)
    ax.set_xlim(x[0],x[-1])
    ax.set_ylim(-3.08,1.42)
    ax.set_yticks([-3,-2,-1,0,1])
    ax.set_ylabel(r'($p$ − threshold) × $10^6$' if compact else r'($p$ − rank threshold) × $10^6$',fontsize=8)
    ax.set_xticks([])
    ax.spines['bottom'].set_visible(False)
    return a,b


def membership(fig,box,data,compact=False):
    x,y,k=margins(data)
    a,b=x[k==k.max()][[0,-1]]
    ax=fig.add_axes(box)
    ax.axvspan(a,b,facecolor=FOAM,alpha=.66)
    ax.step(x,k,where='post',lw=2,color=INK)
    ax.set_xlim(x[0],x[-1])
    ax.set_ylim(k.min()-.8,k.max()+.9)
    ax.set_yticks([k.min(),k.max()],labels=[f'{k.min():,}',f'{k.max():,}'])
    ax.set_xticks([.03330,.03336,.03344,.03352],labels=['0.03330','0.03336','0.03344','0.03352'])
    ax.set_ylabel('List size')
    ax.set_xlabel('Position on the linear path',labelpad=3)
    ax.text((a+b)/2,k.min()+1.45,'Three genes selected',fontsize=8.1 if compact else 7.6,
            color=TEAL,weight='bold',ha='center',va='center')


def make(out,source):
    validate(source)
    theme()
    data=read(source/'example.csv')
    cohort=read(source/'paths.csv')
    z=cohort[0]
    fig=plt.figure(figsize=(7.32,4.82))
    title(fig,.012,.959,'A','Two genes cross the same rank threshold')
    text(fig,.014,.901,'Cortex, linear path  |  NCBI Gene IDs  |  BH rank 2,759',7.55,color=MUTED)
    trace(fig,[.102,.467,.417,.373],data)
    title(fig,.012,.397,'B','The entire list returns to its prior state')
    membership(fig,[.102,.171,.417,.155],data)
    text(fig,.016,.038,'Both changes fall between grid points 0.03 and 0.04.',7.55,color=MUTED)
    title(fig,.557,.959,'C','What a 101-point grid misses')
    text(fig,.559,.901,'Individual gene entries and exits',8.15,weight='bold')
    for x,c,label in [(.561,TEAL,'Observed'),(.738,ORANGE,'Missed')]:
        text(fig,x,.848,'■',10,color=c);text(fig,x+.024,.848,label,7.6,color=INK)
    for row,(s,label) in enumerate(zip(cohort,['Cortex: linear','Cortex: log-ratio','Blood: linear','Blood: input refit'])):
        h=.778-row*.142
        total=int(s['moves'])
        count=int(s['grid101'])
        assert total==count+int(s['missed'])
        text(fig,.559,h,label,8.1,weight='bold')
        text(fig,.986,h,f'{total:,} changes',7.6,color=MUTED,ha='right')
        bar=fig.add_axes([.56,h-.09,.425,.067])
        bar.set_axis_off();bar.set_xlim(0,total);bar.set_ylim(0,1)
        for x,num,c in [(0,count,TEAL),(count,total-count,ORANGE)]:
            bar.barh([.5],[num],left=[x],height=.99,color=c)
            bar.text(x+num/2,.5,f'{num:,}',color='white',ha='center',va='center',fontsize=8,weight='bold')
    text(fig,.56,.204,'Complete returns missed by the grid',8.05,weight='bold')
    for name,x,items in [('Cortex',.56,cohort[:2]),('Blood',.788,cohort[2:])]:
        text(fig,x,.144,name,7.6,color=MUTED)
        text(fig,x,.081,'  |  '.join(f"{r['missed_roundtrips']}/{r['returns']}" for r in items),10.4,color=ORANGE,weight='bold')
    text(fig,.56,.024,'Paths in the order shown above.',7.35,color=MUTED)
    save(fig,out,'Figure_2','Different triggers for a shared entry and exit on the LIBD path')
    fig=plt.figure(figsize=(7.46,3.15))
    text(fig,.014,.941,'NormCouple-Tx',12,weight='bold',color=TEAL)
    text(fig,.26,.941,'Different genes trigger entry and exit.',11,weight='bold')
    text(fig,.016,.836,'Discovery threshold at rank 2,759',8.9,weight='bold')
    trace(fig,[.105,.45,.416,.304],data,True)
    membership(fig,[.105,.194,.416,.193],data,True)
    text(fig,.564,.835,'Same 931 switching genes',9.5,weight='bold')
    text(fig,.564,.757,'Cortex, linear path  |  16,161 genes',8,color=MUTED)
    total=int(z['moves'])
    for h,name,cnt,col in [(.625,'101 grid points',int(z['grid101']),BLUE),(.415,'Event scan',total,TEAL)]:
        text(fig,.564,h,name,8.4,color=INK)
        text(fig,.983,h,f'{cnt:,}',10.5,color=col,weight='bold',ha='right')
        bar=fig.add_axes([.565,h-.107,.417,.065])
        bar.set_axis_off();bar.set_xlim(0,total)
        bar.barh([0],[total],color=GRID);bar.barh([0],[cnt],color=col)
    text(fig,.563,.175,f"{z['missed']} entries or exits missed",10,weight='bold',color=ORANGE)
    text(fig,.563,.076,f"All {z['returns']} complete returns fell between grid points.",7.65)
    save(fig,out,'Graphical_Abstract','NormCouple-Tx: local triggers of BH list changes')


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--source',type=Path,default=HERE.parents[1]/'figure_inputs')
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--baseline',type=Path,help='Optionally carry over the other nine figures from the same completed study')
    args=ap.parse_args()
    if not args.source.is_dir():
        ap.error('Supply --source EVENT_OUTPUT/source or the figure_inputs directory in Supplementary File 3.')
    if args.baseline:
        if args.out.resolve()==args.baseline.resolve():
            ap.error('Keep the baseline receipts intact; choose a separate output directory')
        args.out.mkdir(parents=True,exist_ok=True)
        for stem in ['1','3','4','5','S1','S2','S3','S4','S5']:
            for ext in ('pdf','png'):
                name='Figure_'+stem+'.'+ext
                shutil.copy2(args.baseline/name,args.out/name)
    make(args.out,args.source)

