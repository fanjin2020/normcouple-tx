"""Shared artwork settings; figures are laid out at their final physical size."""
import csv
import gzip
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

INK, MUTED, TEAL, ORANGE = "#192f39", "#4d636d", "#00766f", "#a84418"
BLUE, EDGE, GRID, FOAM, PALE = "#27566d", "#c5d2d5", "#e3ebed", "#d7ebe6", "#ebf1f3"
ALPHA = .05


def theme():
    mpl.rcParams.update({
        "font.family":"DejaVu Sans", "font.size":8, "pdf.fonttype":42, "svg.fonttype":"none",
        "axes.labelcolor":INK, "axes.edgecolor":MUTED, "axes.linewidth":.65,
        "axes.labelsize":8, "axes.titlesize":9, "axes.titleweight":"bold",
        "text.color":INK, "xtick.color":MUTED, "ytick.color":MUTED,
        "xtick.labelsize":7, "ytick.labelsize":7, "xtick.major.size":3, "ytick.major.size":3,
        "axes.spines.top":False, "axes.spines.right":False, "axes.spines.bottom":True,
        "axes.spines.left":True, "axes.unicode_minus":False, "hatch.linewidth":.55,
        "legend.frameon":False, "figure.facecolor":"white", "savefig.facecolor":"white",
    })


def read(path):
    path = Path(path)
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        w=csv.writer(f)
        w.writerow(fields)
        w.writerows(rows)


def one(rows, **fields):
    r = [r for r in rows if all(str(r[k]) == str(v) for k,v in fields.items())]
    if len(r) != 1:
        raise ValueError(f"Expected one row for {fields}; found {len(r)}")
    return r[0]


def text(fig,x,y,s,size=8,**kw):
    return fig.text(x,y,s,fontsize=size,va=kw.pop("va","center"),**kw)


def title(fig,x,y,letter,name):
    text(fig,x,y,letter.upper(),10.2,fontweight="bold",color=TEAL)
    text(fig,x+.032,y,name,9.1,fontweight="bold")


def guides(ax,axis="x"):
    ax.set_axisbelow(True)
    ax.grid(axis=axis,color=GRID,lw=.55)


def save(fig,out,stem,title):
    out.mkdir(parents=True,exist_ok=True)
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    off_axis=set()
    for ax in fig.axes:
        for axis in (ax.xaxis,ax.yaxis):
            lo,hi=sorted(axis.get_view_interval())
            for tick in axis.get_major_ticks()+axis.get_minor_ticks():
                if not lo-1e-12 <= tick.get_loc() <= hi+1e-12:
                    off_axis.update((tick.label1,tick.label2))
    for obj in fig.findobj(mpl.text.Text):
        if obj not in off_axis and obj.get_visible() and obj.get_text() and obj.get_figure() is fig:
            b=obj.get_window_extent(renderer)
            if b.width and b.height and (b.x0 < -1 or b.y0 < -1 or b.x1 > fig.bbox.width+1 or b.y1 > fig.bbox.height+1):
                raise ValueError(f"{stem}: label extends past the canvas: {obj.get_text()!r}")
    fig.savefig(out/(stem+".pdf"),metadata={"Title":title,"Creator":"NormCouple-Tx","CreationDate":None,"ModDate":None})
    fig.savefig(out/(stem+".png"),dpi=360)
    plt.close(fig)
