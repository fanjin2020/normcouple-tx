"""Independent formation of the analytical dtangle input path and QC of archived inputs."""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
from replay import PREP,RAW,ARCH,HOME,OUT,LINUX,geo
from collections import Counter
import numpy as np, pandas as pd, json, sys
def save(key,obj):
    (OUT/(key+'.json')).write_text(json.dumps(obj,indent=2,default=lambda v:v.item(),allow_nan=False),encoding='utf8')
def require(a,b,tol=1e-9):
    diff=np.max(np.abs(np.asarray(a)-np.asarray(b)))
    assert diff<tol,diff
    return float(diff)
def rebuild():
    b=PREP/'all59'
    samples=pd.read_csv(b/'samples.csv',index_col=0)
    ids=samples.index
    assert len(ids)==59 and ids.is_unique and np.all(ids==samples.donor_id)
    meta=geo.read_meta(RAW/geo.FILES['bulk_meta'])
    ref=geo.read_meta(RAW/geo.FILES['ref_meta'])
    assert {x['gsm'] for x in meta if x['donor']=='SLE_21'}=={'GSM3057271','GSM3057272'}
    ages=[]
    T=pd.read_csv(RAW/geo.FILES['bulk_counts'],sep='\t',index_col=0)
    assert T.shape==(62069,120) and T.index.is_unique and T.columns.is_unique and T.to_numpy().min()>=0
    assert set(T.columns)==set(x['title'].split()[-1] for x in meta)
    bulk=[]
    for i in ids:
        group=[r for r in meta if r['donor']==i]
        assert len(group)==2 and i!='SLE_21'
        for rec in group:
            assert (rec['phenotype']=='SLE')==samples.loc[i,'exposure']
            assert (rec['gender']=='M')==samples.loc[i,'cov_sex_male']
            assert ('C7JK7ANXX' in rec['title'])==samples.loc[i,'cov_flowcell_caseonly']
        ages.append(int(group[0]['age']))
        bulk.append(T[[x['title'].split()[-1] for x in group]].sum(axis=1))
    require((np.array(ages)-np.mean(ages))/np.std(ages,ddof=1),samples.cov_age)
    assert samples.exposure.sum()==30 and samples.cov_flowcell_caseonly.sum()==12
    B=pd.concat(bulk,axis=1); B.columns=ids
    Z=pd.read_csv(RAW/geo.FILES['ref_counts'],sep='\t',index_col=0)
    assert Z.shape==(50045,134) and Z.index.is_unique
    aux={}
    for c in geo.CELL:
        rows=[r for r in ref if r['diseasestatus']=='Healthy Control' and r['celltype']==c]
        assert len(rows)==len(set(r['donorid'] for r in rows))==4
        z=Z[[r['title'] for r in rows]]
        assert z.min().min()>=0 and z.sum().min()>0
        aux[c]=(z/z.sum()).mean(axis=1)
    R=pd.DataFrame(aux).loc[Z.index.intersection(B.index)]
    marks=[]
    for c in R:
        score=(R[c]*1e6+1)/(R.drop(columns=c).max(axis=1)*1e6+1)
        marks.extend(score[(R[c]*1e6>=10)&(score>1)].sort_index().nlargest(25).index)
    assert len(set(marks))==150 and marks==pd.read_csv(PREP/'markers.csv').gene_id.tolist()
    R=R.loc[marks].to_numpy()
    mass=R.sum(axis=0);anchor=mass.mean()
    held=pd.read_csv(PREP/'denominators.csv',index_col=0).loc[ids]
    lib=B.sum(axis=0)
    require(lib,held.raw_library)
    count=B.loc[marks].T.to_numpy()
    require(count.sum(axis=1),held.marker_reads)
    mask=((B*1000000>=lib).sum(axis=1)>=30)&~B.index.isin(marks)
    y0=pd.read_csv(b/'expression.csv.gz',index_col=0,float_precision='round_trip')
    assert y0.index.equals(B.index[mask]) and y0.columns.equals(ids) and len(y0)==14522 and y0.index.is_unique
    eff=held.TMM_effective_library.to_numpy()
    err=require(np.log2(1+1e6*B.loc[mask].to_numpy()/eff),y0)
    gamma=pd.read_csv(PREP/'preparation_summary.csv').dtangle_gamma[0]
    assert 0<gamma<2
    # Exact numerical input model: positive exponential factors; the second
    # closure in R cancels the first. Only the reference's own markers enter.
    A=count.reshape(59,6,25)*1e6/eff[:,None,None]
    U=np.log(anchor*eff/count.sum(axis=1))
    C=np.stack([R[25*i:25*i+25,i] for i in range(6)])*1e6
    V=np.log(anchor/mass)
    X=np.column_stack([np.ones(len(ids)),samples.drop(columns='donor_id').to_numpy()])
    Y=np.ascontiguousarray(y0.to_numpy().T)
    crit=np.fromfile(ARCH/'continuous'/'all59_bh_critical.bin',dtype='<f8')
    assert len(crit)==len(y0) and np.all(np.diff(crit)<0)
    fa,fb=[pd.read_csv(b/f'fractions_{k}.csv',index_col=0).loc[ids].to_numpy() for k in 'ab']
    np.savez(OUT/'model.npz',X=X,Y=Y,A=A,U=U,C=C,V=V,mass=mass,gamma=gamma,crit=crit,
             fa=fa,fb=fb,genes=y0.index.to_numpy(str),ids=ids.to_numpy(str))
    return dict(donors=len(ids),affected=int(samples.exposure.sum()),markers=len(marks),family=len(y0),expression_max_diff=err)
class Data:
    def __init__(self,kind='refit'):
        self.__dict__.update(np.load(OUT/'model.npz'))
        self.kind=kind
    def fractions(self,t):
        if self.kind=='linear':return self.fa*(1-t)+self.fb*t
        v=np.log1p(self.A*np.exp(self.U*t)[:,None,None]).mean(axis=2)
        c=np.log1p(self.C*np.exp(self.V*t)[:,None]).mean(axis=1)
        q=np.exp((v-c)/self.gamma-t*np.log(self.mass))
        return q/q.sum(axis=1,keepdims=True)
    def design(self,t):
        return np.column_stack([self.X,self.fractions(t)[:,1:]])
    def fit(self,t,ix=slice(None)):
        D=self.design(t)
        assert np.linalg.matrix_rank(D)==10
        inv=np.linalg.pinv(D);y=self.Y[:,ix];b=inv@y
        h=(D*inv.T).sum(axis=1)
        assert np.max(h)<1
        se=np.linalg.norm((y-D@b)*(inv[1]/(1-h))[:,None],axis=0)
        assert min(se)>0
        return b[1],se
    def p(self,t):
        b,s=self.fit(t)
        return pv(np.abs(b)/s)
def pv(t):
    # Integral of cos^48 under u=atan(t/7), independent of R's pt.
    a=np.arctan(t/7);sn,cs=np.sin(a),np.cos(a)
    v,d=a,np.pi/2
    for i in range(2,49,2):
        v=(sn*cs**(i-1)+(i-1)*v)/i
        d=d*(i-1)/i
    return (1-v/d).clip(0,1)
def bh(p):
    ii=p.argsort()
    v=p[ii]*len(p)/np.arange(1,len(p)+1)
    q=np.empty_like(p)
    q[ii]=np.minimum.accumulate(v[::-1])[::-1].clip(max=1)
    return q
def audit(report):
    d=Data()
    report['critical_p_max_diff']=require(pv(d.crit),np.arange(1,len(d.crit)+1)*.05/len(d.crit),1e-11)
    loci=[PREP/'native',ARCH/'path']
    res=pd.read_csv(ARCH/'all59'/'genes.csv',index_col=0).loc[d.genes]
    D=pd.read_csv(loci[0]/'path_fractions.csv')
    expected=[pd.read_csv(lo/'calls_all59_input_refit.csv.gz',index_col=0).loc[d.genes].to_numpy() for lo in loci[:2]]
    report['call_matrices']=['native R','baseline R']
    report['event_tables']=['native R','baseline R']
    steps=[];dex=[];h0=None;rows=[]
    for j in range(41):
        t=j/40
        f=D[np.isclose(D.t,t)].set_index('sample_id').loc[d.ids,list(geo.CELL)]
        dex.append(require(d.fractions(t),f,1e-10))
        b,s=d.fit(t)
        p=pv(abs(b)/s);q=bh(p);h=q<=.05
        assert all(np.array_equal(h,v[:,j]) for v in expected)
        if j in (0,40):
            k=str(j//40)
            report['endpoint_max_diff_'+k]=[require(v,res[u+k],1e-8) for v,u in [(b,'beta'),(s,'se'),(q,'q')]]
        if j:
            for i in np.flatnonzero(h!=h0):
                alt=steps[-1].copy();alt[i]=p[i]
                rows.append((j,d.genes[i],int(h[i]),int((bh(alt)[i]<=.05)!=h[i])))
        h0=h;steps.append(p)
    assert len(rows)==343
    for loc in loci:
        ev=pd.read_csv(loc/'path_local_events.csv')
        ev=ev[ev.cohort=='all59']
        assert sorted(rows)==sorted(zip(ev.step,ev.gene,ev.gain,ev.peers_needed))
    report.update(fraction_max_diff=max(dex),grid_decisions=41*len(p),step_crossings=len(rows))
    np.save(OUT/'grid41.npy',np.asarray(steps))
    save('input_audit',report);print(report,flush=True)
if __name__=='__main__':audit(rebuild())
