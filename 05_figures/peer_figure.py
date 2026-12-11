"""Full-family BH rank check for a minimum peer-replacement witness."""
import numpy as np
from style import ALPHA, one, read, write


def proof(directory, out):
    records=read(directory/"decisions.csv.gz")
    ids=[r["gene"] for r in records]
    if len(set(ids))!=len(ids): raise ValueError("Nonunique peer identifiers")
    lookup={g:i for i,g in enumerate(ids)}
    i=lookup["429"]
    chosen=one(read(directory/"peer_witnesses.csv"),gene="429")
    names=chosen["witness_gene_ids"].split(";")
    if chosen["direction"]!="loss" or len(set(names))!=len(names) or len(names)!=int(chosen["minimum_peers"]) or "429" in names:
        raise ValueError("Invalid ASCL1 loss witness")
    w=np.array([lookup[g] for g in names]);m=len(ids)
    x,y=np.array([(float(r["p0"]),float(r["p1"])) for r in records]).T
    if not np.all((x>=0)&(x<=1)&(y>=0)&(y<=1)): raise ValueError("Invalid family p value")
    pre=x.copy();pre[i]=y[i];post=pre.copy();post[w]=y[w]
    rk=np.arange(1,m+1);cut=ALPHA*rk/m
    margins=np.array([np.searchsorted(np.sort(v),cut,side="right")-rk for v in (pre,post,y)])
    eligible=cut>=y[i]
    ir=np.flatnonzero(eligible)[np.argmax(margins[0,eligible])]
    need=int(margins[0,ir]+1)
    if not (need==len(w) and margins[1,eligible].max()<0 and margins[2,eligible].max()<0):
        raise ValueError("Witness sufficiency or independent rank lower bound failed")
    def target_q(p):
        ordered=np.sort(p)
        start=np.searchsorted(ordered,p[i],side="right")-1
        return min(1.,float(np.min(ordered[start:]*m/rk[start:])))
    qa,qb=target_q(pre),target_q(post)
    assert qa<=ALPHA<qb
    data=out/"source_data"
    write(data/"ascl1_replacements.csv",("gene","TMM_p","MRN_p"),((ids[j],x[j],y[j]) for j in w))
    write(data/"ascl1_rank_check.csv",("rank","BH_critical_p","target_eligible","TMM_peers_minus_rank","witness_minus_rank","MRN_peers_minus_rank"),
          zip(rk,cut,eligible.astype(int),*margins,strict=True))
    write(data/"ascl1_minimum.csv",("rank","lower_bound","witness_size","q_before","q_after"),
          [(int(rk[ir]),need,len(w),qa,qb)])
    return dict(ranks=rk,cut=cut,margins=margins,ir=ir,minimum=need,q0=qa,qw=qb,p0=x[i],p1=y[i],
                gates=[float(records[i]["gate0"]),float(records[i]["gate1"])])
