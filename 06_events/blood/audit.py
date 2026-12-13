"""Independent full-family checks on the tight brackets; no rank-search routines used here."""
from inputs import *
from replay import BASE,DATA,PREP
import gzip,hashlib,subprocess
def read(n):return json.loads((OUT/(n+'.json')).read_text('utf8'))
def provenance():
    raw=read('inputs')
    from replay import SRC
    head='verified baseline inputs'
    matched=[]
    for name,digest in raw.items():
        group,rel=name.split('/',1)
        assert group in ('raw','code')
        file=(RAW if group=='raw' else SRC)/rel
        assert hashlib.sha256(file.read_bytes()).hexdigest()==digest
        if group=='code':matched.append(rel)
    assert len(matched)==4
    def content(p):
        b=p.read_bytes()
        return (gzip.decompress(b) if p.suffix=='.gz' else b).replace(b'\r\n',b'\n')
    names=['cohort','target_lanes','reference_libraries','markers','analyzed_lanes','all59/samples',
           'all59/expression','denominators','reference_scale','all59/fractions_a','all59/fractions_b']
    for k in names:
        f=k+('.csv.gz' if k.endswith('expression') else '.csv')
        assert content(PREP/f)==content(DATA/'prepared'/'blood'/f),f
    d=Data()
    assert (d.X[:,1]==pd.read_csv(PREP/'all59/samples.csv').exposure).all()
    for f in 'ab':
        x=pd.read_csv(PREP/('all59/fractions_'+f+'.csv'),index_col=0)
        assert list(x.columns)==list(geo.CELL) and (x.index==d.ids).all()
        require(x.sum(axis=1),np.ones(59))
    rec=geo.read_meta(RAW/geo.FILES['bulk_meta'])
    groups={r['donor'] for r in rec}
    assert groups-set(d.ids)=={'SLE_21'}
    for row in groups:
        pair=[r for r in rec if r['donor']==row]
        assert len(pair)==2 and all(pair[0][k]==pair[1][k] for k in ['phenotype','gender','age'])
    ref=geo.read_meta(RAW/geo.FILES['ref_meta'])
    cells=[{r['donorid'] for r in ref if r['diseasestatus']=='Healthy Control' and r['celltype']==c} for c in geo.CELL]
    assert len(set.union(*cells))==4
    return dict(release=head,release_files=matched,input_hashes=len(raw),identical_tables=len(names),n_ref_donors=4,condition_number_max_41=max(float(np.linalg.cond(d.design(i/40))) for i in range(41)))
def select(p):
    v=np.sort(p)
    k=np.where(v<=np.arange(1,len(v)+1)/(20*len(v)))[0]
    return p<=(k[-1]+1)/(20*len(v)) if len(k) else np.zeros(len(p),dtype=bool)
def examine(kind):
    d=Data(kind)
    es=pd.read_csv(OUT/(kind+'_isolated.csv'),float_precision='round_trip')
    trans=pd.read_csv(OUT/(kind+'_transitions.csv'))
    gene_dex={g:k for k,g in enumerate(d.genes)}
    p0=d.p(0);p1=d.p(1);base=select(p0);last=select(p1)
    state=base.copy()
    margin=1;changes=[];rows=[];extras=0
    assert not trans.duplicated(['gene','event']).any()
    for e in es.itertuples(index=False):
        l=d.p(e.t_left);r=d.p(e.t_right)
        a=select(l);b=select(r)
        assert np.array_equal(a,state) and a.sum()==e.old and b.sum()==e.new
        state=b
        crew=np.flatnonzero(a!=b)
        assert set(d.genes[crew])==set(e.members.split(';'))
        k=max(e.old,e.new)
        i=gene_dex[e.trigger]
        top=k/(20*len(d.genes))
        assert np.array_equal(np.flatnonzero((l<=top)!=(r<=top)),[i])
        assert bool(b[i])==(e.new>e.old)
        margin=min(margin,abs(l[i]-top),abs(r[i]-top))
        for j in crew:
            u=l.copy();v=r.copy()
            u[j]=r[j];v[j]=l[j]
            assert np.array_equal(select(u),b if i==j else a)
            assert np.array_equal(select(v),a if i==j else b)
            rows.append((e.event,d.genes[j],e.trigger,int(i!=j),'gain' if b[j] else 'loss'))
        # Select one interior point in each open interval independently.
        t=(e.t_right+(es.t_left.iloc[e.event] if e.event<len(es) else 1))/2
        assert np.array_equal(select(d.p(t)),b)
        if e.event%100==0:print(kind,e.event,flush=True)
    assert np.array_equal(state,last)
    assert sorted(rows)==sorted(trans[['event','gene','trigger','passenger','direction']].itertuples(index=False,name=None))
    before_reentry=trans[trans.direction=='gain'].groupby('gene',sort=False)
    grid=pd.read_csv(OUT/(kind+'_gains.csv'))
    assert set(grid.gene)==set(d.genes[last&~base])
    assert set(trans.gene)==set(d.genes[np.any(np.stack([select(d.p(j/40))!=base for j in range(41)]),axis=0)])
    for z in grid.itertuples(index=False):
        block=before_reentry.get_group(z.gene)
        assert block.passenger.iloc[0]==z.first_passenger and block.passenger.iloc[-1]==z.last_passenger
        assert block.trigger.iloc[-1]==z.trigger_at_last
        j=gene_dex[z.gene]
        q=p0.copy();q[j]=p1[j]
        assert z.endpoint_peer==int(not select(q)[j])
    counts=trans.gene.value_counts()
    grid['n_entries']=[len(before_reentry.get_group(g)) for g in grid.gene]
    grid['n_switches']=counts[grid.gene].values
    assert all(2*grid.n_entries-1==grid.n_switches)
    def sub(g):
        return dict(n=len(g),endpoint_first=int((g.endpoint_peer!=g.first_passenger).sum()),
          endpoint_last=int((g.endpoint_peer!=g.last_passenger).sum()),step41_first=int((g.peer_grid_41!=g.first_passenger).sum()),
          step41_last=int((g.peer_grid_41!=g.last_passenger).sum()))
    m=read(kind+'_summary')
    for b in m['grid']:
        n=b['n']
        intervals=np.floor((es.t_left.values+es.t_right.values)/2*(n-1)).astype(int)
        assert np.all(intervals==np.floor(es.t_left*(n-1))) and np.all(intervals==np.floor(es.t_right*(n-1)))
        interval=pd.Series(intervals,index=es.event)
        cc=trans.groupby([trans.event.map(interval),trans.gene]).size()
        lost=cc-cc%2
        assert cc.sum()-lost.sum()==b['all_transitions']
        for (bin,g),k in cc[cc>1].items():
            changes.append(dict(grid=n,bin_from_0=bin,gene=g,actual=k,observed=k%2,missed=k-k%2))
    bins=pd.DataFrame(changes)
    bins.to_csv(OUT/(kind+'_within_grid_reversals.csv'),index=False)
    z=bins[bins.grid==41]
    return grid,dict(transitions=len(rows),double_substitutions=2*len(rows),
       min_margin=float(margin),endpoint_gains=sub(grid),single_entry=sub(grid[grid.n_entries==1]),
       unobserved41=int(z.missed.sum()),genes_with_missed41=int(z.gene.nunique()),
       multiple_switches=int((counts>1).sum()),endpoint_same_genes=int((counts%2==0).sum()))
if __name__=='__main__':
    rep=provenance();print(rep,flush=True)
    a,rep['refit']=examine('refit');print(rep['refit'],flush=True)
    b,rep['linear']=examine('linear');print(rep['linear'],flush=True)
    assert a.gene.equals(b.gene) and a.endpoint_peer.equals(b.endpoint_peer)
    solo=(a.n_entries==1)&(b.n_entries==1)
    def compare(mask):
        return dict(n=int(mask.sum()),first=int(sum((a.first_passenger!=b.first_passenger)&mask)),
             last=int(sum((a.last_passenger!=b.last_passenger)&mask)),
             trigger=int(sum((a.trigger_at_last!=b.trigger_at_last)&mask)))
    rep['all']=compare(solo|~solo);rep['single_both']=compare(solo)
    out=pd.merge(a,b,on=['gene','endpoint_peer'],suffixes=['_refit','_linear'],validate='one_to_one')
    out.to_csv(OUT/'paired_gains.csv',index=False)
    print(rep,flush=True);save('audit',rep)
