from base import *
def run():
    dirs();d=Data();report={}
    src={}
    for k in ['02_preprocess/cortex.py','02_preprocess/cortex.R','03_analyze/paths/core.py','03_analyze/paths/logratio.py']:
        src[k]=sha(SRC/k)
    report['baseline_files']=src
    lock=json.loads((PREP/'.completed.json').read_text())
    for k,s in lock['plan']['dependencies'].items():
        if k!='fraction_source':assert sha(RAW/k)==s,k
    for k,s in lock['files'].items():assert sha(PREP/k)==s,k
    report['mode']=json.loads((PREP/'input_mode.json').read_text())
    report['raw_inputs']=lock['plan']['dependencies'];report['prepared_inputs']=lock['files']
    sys.path.insert(0,str(SRC/'02_preprocess'))
    import cortex
    s=cortex.cohort(RAW/'GSE125583_family.soft.gz')
    assert s==[(v['sample_id'],v['subject'],int(v['exposure']),float(v['age']),int(v['male'])) for v in d.samples]
    report.update(donors=len(s),case=sum(v[2] for v in s),male=sum(v[4] for v in s))
    print('GEO mapping verified',len(s),flush=True)
    genes,X=cortex.counts(RAW/'GSE125583_RAW.tar',s)
    assert genes.tolist()==[v['gene'] for v in read(PREP/'background.csv')]
    assert np.array_equal(np.memmap(PREP/'counts.bin',dtype='<i4',mode='r',shape=X.T.shape),X.T)
    p=read(RAW/'clinical_marker_mapping.csv');mapped={r['ensembl'] for r in p}
    excluded={v['entrez'] for v in read(RAW/'gene_id_mapping_snapshot.csv.gz') if v['ensembl'] in mapped}
    excluded.update(v['entrez'] for v in p if v['included']=='True')
    lib=X.sum(0,dtype=np.int64)
    mask=(X.astype('int64')*1000000>=lib).sum(1)>=144
    keep=mask&~np.isin(genes,list(excluded))
    assert sorted(genes[keep])==list(d.genes)
    report.update(counts=tuple(X.shape),cpm=int(mask.sum()),removed_markers=int(sum(mask&~keep)),family=int(keep.sum()))
    subprocess.run([RS,'--vanilla',ROOT/'tmm.R',RAW,PREP,TMP/'r_check.bin'],check=True)
    arr=np.fromfile(TMP/'r_check.bin','<f8')
    tmm=arr[:N];report['tmm_relative_error']=check(tmm/np.loadtxt(PREP/'tmm.txt'),1,1e-10)
    report['crit_max_error']=check(arr[N:],d.crit,1e-10)
    report['t_probability_error']=check(prob(d.crit),np.arange(1,M+1)/20/M,1e-11)
    ix={v:k for k,v in enumerate(genes)}
    y=np.memmap(PREP/'y.bin',dtype='<f8',mode='r',shape=d.Y.shape)
    err=0.
    for j in range(0,M,512):
        k=[ix[v] for v in d.genes[j:j+512]]
        err=max(err,check(np.log1p(1e6*X[k].T/tmm[:,None])/np.log(2),y[:,j:j+512]))
    report['expression_max_diff']=err
    del X
    print('counts, library and response',report['family'],err,flush=True)
    ar=read(ARC/'estimates.csv');dec=read(ARC/'decisions.csv.gz')
    assert [x['gene'] for x in ar]==[x['gene'] for x in dec]==list(d.genes)
    ends=[];P=[];diff={}
    for i in [0,1]:
        b,se=d.fit(i);p=prob(abs(b)/se);q=bh(p)
        for name,r,obj in [('beta',ar,b),('se',ar,se),('p',dec,p),('q',dec,q)]:
            diff[name+str(i)]=check([float(v[name+str(i)]) for v in r],obj)
        ends.append(q<=.05);P.append(p)
    changed=np.flatnonzero(ends[0]!=ends[1])
    assert [int(v.sum()) for v in ends]==[2752,2031] and len(changed)==817
    calc={};w=read(ARC/'peer_witnesses.csv')
    for j in changed:
        z=P[0].copy();z[j]=P[1][j]
        calc[d.genes[j]]=int((bh(z)[j]<=.05)!=ends[1][j])
    assert calc=={v['gene']:int(int(v['minimum_peers'])>0) for v in w}
    report.update(endpoint_error=diff,peer=sum(calc.values()),crossings=len(changed))
    print('endpoints',diff,len(changed),sum(calc.values()),flush=True)
    gr=[];classes={}
    for kind in KINDS:
        d.kind=kind
        cls=read(LINUX/'paths'/kind/'gene_classes.csv.gz')
        assert [v['gene'] for v in cls]==list(d.genes)
        assert all([int(v[a]) for v in cls]==h.astype(int).tolist() for a,h in zip(['endpoint_A','endpoint_B'],ends))
        classes[kind]=dict(Counter(x['class'] for x in cls))
        g=np.empty((201,M),bool)
        for i in range(201):g[i]=d.mask(i/200)
        np.save(TMP/(kind+'_masks.npy'),g)
        expected={int(x['points']):x for x in read(LINUX/'paths/grid.csv') if x['path']==kind}
        for n in GRIDS:
            x=g[::200//(n-1)]
            assert x.shape==(n,M)
            switches=np.any(x!=x[0],axis=0)
            cnt=int(switches.sum());hi=int((switches&~x[0]&~x[-1]).sum());ho=int((switches&x[0]&x[-1]).sum())
            events=int((x[1:]!=x[:-1]).sum())
            if n in expected:assert [cnt,hi,ho]==[int(expected[n][v]) for v in ['witnessed','hidden_entries','hidden_exits']]
            gr.append(dict(kind=kind,n=n,genes=cnt,hidden_in=hi,hidden_out=ho,changes=events))
        print(kind,gr[-2:],classes[kind],flush=True)
    report.update(linux_classes=classes)
    write(OUT/'grid_refits.csv',gr);save('baseline',report)
if __name__=='__main__':run()
