"""Clinical dose perturbations on newly fitted core endpoints (GPL-3.0-or-later)."""
import sys, tempfile, subprocess
from pathlib import Path
import numpy as np
import pandas as pd
up,run,out=map(lambda x:Path(x).resolve(),sys.argv[1:4])
rscript=sys.argv[4];libs=list(map(Path,sys.argv[5:]))
sys.path.insert(0,str(up))
from pipeline.io import ROOT,atomic_json,read_json,sha,digest,verify_receipt,receipt
from pipeline.sensitivity import aligned
from pipeline.probe_audit import design,stats,METHODS,COHORTS,REFS
from pipeline.cross_method import _setup_runtime
from pipeline.clinical_probes import build
from pipeline.run import validate_run

# Adapted from the pinned NormCouple-Tx clinical probe engine. Confirm fits
# against this same run's endpoints, not against stored publication tables.
def subset_audit(bank, tmp, cohort, ref, sign, rscript, libs, engine, bh, fit_table):
    rec=read_json(bank/'receipt.json')
    if rec.get('protocol')!=sign: raise ValueError('Unmatched clinical receipt: '+str(bank))
    verify_receipt(bank,rec['files'])
    plan=read_json(bank/'plan.json')
    ids=plan['sample_ids']; genes=np.asarray(plan['genes'])
    x=np.asarray(plan['exposure'],float); tests=np.asarray(plan['test_rows'],dtype=int)
    meta=aligned(pd.read_csv(bank.parent/'cohort.csv',dtype={'sample_id':str}),ids,'cohort')
    if not np.array_equal(meta.group.eq('AD').to_numpy(float),x): raise ValueError('Exposure differs from frozen design')
    cov=(np.column_stack([(meta.age_numeric-meta.age_numeric.mean())/meta.age_numeric.std(ddof=1),meta.sex.eq('M')])
         if cohort=='GSE125583' else meta.sequencing_batch.eq(2).to_numpy(float)[:,None])
    raw_path=bank/'raw.bin'
    if raw_path.stat().st_size!=8*len(genes)*len(ids): raise ValueError('Incorrect clinical matrix dimensions')
    raw=np.memmap(raw_path,mode='r',dtype='<f8',shape=(len(genes),len(ids)),order='F')
    raw_hash=sha(raw_path)
    if 'engine_reuse.json' in rec['files'] and raw_hash!=read_json(bank/'engine_reuse.json')['raw_sha256']:
        raise ValueError('Raw matrix differs from original estimator reuse receipt')
    y=np.memmap(bank/'outcomes.bin',mode='r',dtype='<f8',shape=(len(ids),len(tests)),order='F')
    den=pd.read_csv(bank/'outcome_denominator.csv',header=None).iloc[:,0].to_numpy(float)
    if len(den)!=len(ids) or not np.isfinite(den).all() or (den<=0).any():
        raise ValueError('Invalid sealed baseline denominator vector')
    for ii in np.array_split(np.arange(len(tests)),16):
        if not np.allclose(y[:,ii].T,np.log2(raw[tests[ii]-1]/den*1e6+1),rtol=1e-12,atol=1e-12):
            raise ValueError('Saved outcome is not the unperturbed TMM response')
    jobs=design(raw,genes,tests,plan['marker_rows'])
    if not set(plan['stress_rows']).issubset(plan['marker_rows']) or len(set(plan['stress_rows']))!=len(plan['stress_rows']):
        raise ValueError('Invalid marker positive-control subset')
    jobs[-1]['rows']=plan['stress_rows']
    raw_totals=raw.sum(axis=0)
    panel=pd.DataFrame([dict(selection=j['kind'],gene_id=genes[r-1],baseline_mean_cpm=float((raw[r-1]/raw_totals).mean()*1e6))
                        for j in jobs
                        if j['step']>0 and j['kind'].startswith(('single_','five_')) for r in j['rows']])
    atlas=pd.DataFrame(dict(row=plan['marker_rows'],cell_class=[plan['classes'][k-1] for k in plan['marker_owner']]))
    atlas['gene_id']=genes[atlas.row.to_numpy()-1]
    atlas['marker_probe']=atlas.row.isin(plan['stress_rows'])
    for _,group in atlas.groupby('cell_class'):
        selected=group.sort_values('gene_id').head(int(np.ceil(.1*len(group))))
        if set(group[group.marker_probe].row)!=set(selected.row): raise ValueError('Marker quota or sorting differs')
    atomic_json(tmp/'probes.json',jobs)
    subprocess.run([rscript,str(ROOT/'pipeline/probe_engine.R'),'clinical',str(bank),str(tmp),*map(str,libs)],check=True)
    d=pd.read_csv(tmp/'dose.csv',dtype={'sample_id':str})
    if d.duplicated(['probe','sample_id']).any() or set(d.probe)!=set(j['id'] for j in jobs):
        raise ValueError('Incomplete measured dose series')
    summaries=[]
    for j in jobs:
        dd=aligned(d[d.probe.eq(j['id'])],ids,'measured dose')
        if not np.array_equal(dd.group,x): raise ValueError('Measured dose has a different sample grouping')
        for group,subset in dd.groupby('group'):
            row=dict(probe=j['id'],group='AD' if group else 'control',samples=len(subset),genes=len(j['rows']))
            for col in ('tested_input_share','library_relative_change','effective_relative_change'):
                if not np.isfinite(subset[col]).all(): raise ValueError('Non-finite measured dose')
                for label,q in [('q25',.25),('median',.5),('q75',.75)]:
                    row[col+'_'+label]=subset[col].quantile(q)
            summaries.append(row)
    res=[]; detail=[]; classes=plan['classes']
    eligible=bool(plan['marker_methods_available'])
    endpoints=fit_table[(fit_table.cohort==cohort)&(fit_table.reference==ref)].set_index(['method','probe'])
    def confirm_fit(method,base_probe,fit,q,available):
        baseline=endpoints.loc[(method,base_probe)]
        if int(available.sum())!=baseline.available_tests or len(q)!=baseline.family_size:
            raise ValueError('Reference test family/availability differs: '+method+'/'+base_probe)
        if available.any() and (int((q<=.05).sum())!=baseline.discoveries or
                not np.isclose(fit['exposure_residual_ss'],baseline.exposure_information,atol=1e-7,rtol=1e-7)):
            raise ValueError('Original coefficient design or discoveries not reproduced: '+method+'/'+base_probe)
    if eligible:
        pred=pd.read_csv(tmp/'probe_fractions.csv',dtype={'sample_id':str})
        frozen=pd.read_csv(bank/'fractions.csv',dtype={'sample_id':str})
    for method in METHODS:
        def props(frame,probe):
            mat=aligned(frame[frame.method.eq(method)&frame.probe.eq(probe)],ids,probe)[classes].to_numpy(float)
            if not np.isfinite(mat).all() or (mat<0).any() or not np.allclose(mat.sum(1),1,atol=1e-8,rtol=0):
                raise ValueError('Invalid fraction matrix')
            return mat/mat.sum(1,keepdims=True)
        if eligible:
            for new,old in [('baseline','baseline'),('test_family_up','test_counts'),('marker_up','marker_counts')]:
                if not np.allclose(props(pred,new),props(frozen,old),rtol=0,atol=1e-9):
                    raise ValueError('New fits disagree with sealed clinical estimator: '+method+'/'+old)
            p0=props(pred,'baseline'); f0,q0,g0=stats(engine,bh,y,x,p0,cov)
            confirm_fit(method,'baseline',f0,q0,g0)
        for j in jobs[1:]:
            row=dict(method=method,probe=j['id'],log_step=j['step'],tested_family=len(tests))
            res.append(row)
            if not eligible:
                row.update(available=False,reason='insufficient_marker_coverage')
                continue
            p1=props(pred,j['id']); f1,q1,g1=stats(engine,bh,y,x,p1,cov)
            if j['id'] in ('marker_up','test_family_up'):
                confirm_fit(method,'marker_counts' if j['id']=='marker_up' else 'test_counts',f1,q1,g1)
            good=g0 & g1
            if not good.any():
                row.update(available=False,reason=f0['reason'] or f1['reason'] or 'no_paired_tests')
                continue
            delta=f1['beta']-f0['beta']; direct=(f1['weights']-f0['weights'])@y
            err=float(np.max(abs(delta-direct)))
            if not np.isfinite(err) or err>1e-8*(1+np.max(abs(delta))): raise ValueError('Weight/refit mismatch')
            status=(q1<=.05)!=(q0<=.05)
            target=np.isin(tests,j['rows'])
            row.update(available=True,reason='',paired_tests=int(good.sum()),weight_check_max_error=err,
                       max_fraction_delta=float(np.abs(p1-p0).max()),bh_crossings=int(status.sum()))
            for scope,mask in [('own',target),('other',~target)]:
                ix=good & mask
                row[scope+'_paired_genes']=int(ix.sum())
                row[scope+'_beta_rms']=np.sqrt(np.mean(delta[ix]**2)) if ix.any() else np.nan
            if j['kind'].startswith(('single_','five_')):
                for k in np.flatnonzero(target):
                    detail.append(dict(method=method,probe=j['id'],gene_id=genes[tests[k]-1],
                        available=bool(good[k]),beta_change=delta[k] if good[k] else np.nan,
                        bh_crossed=bool(status[k]) if good[k] else None))
            if method=='dtangle_marker' and j['kind']!='marker_control' and (row['max_fraction_delta']>1e-10 or np.abs(delta).max()>1e-8):
                raise ValueError('Disjoint fixed-marker negative control responded')
    frames=dict(dose=pd.DataFrame(summaries),probe_effects=pd.DataFrame(res),self_effects=pd.DataFrame(detail),
                markers=atlas.drop(columns='row'),selected_genes=panel)
    for f in frames.values(): f['cohort']=cohort; f['reference']=ref
    manifest=dict(raw=raw_hash,panel_sha256=sha(bank/'A.bin'),reference_receipt=sha(bank/'receipt.json'),
        outcome_sha256=rec['files']['outcomes.bin'],cohort_sha256=sha(bank.parent/'cohort.csv'),
        marker_counts={cls:dict(mapped=int(sum(atlas.cell_class==cls)),probed=int(sum((atlas.cell_class==cls)&atlas.marker_probe))) for cls in classes})
    return frames,manifest

validate_run(run)
base=run/"clinical_estimators"
signature=digest(read_json(base/"protocol.json"))
reference=pd.read_csv(base/"final/method_summary.csv")
with tempfile.TemporaryDirectory(dir=out) as td:
    tmp=Path(td); c,_,engine=_setup_runtime(tmp)
    by_name={};inputs={}
    for cohort in COHORTS:
        for ref in REFS:
            scratch=tmp/(cohort+"_"+ref);scratch.mkdir()
            tables,ids=subset_audit(base/cohort/ref,scratch,cohort,ref,signature,rscript,libs,engine,c.M.bh,reference)
            inputs[cohort+"_"+ref]=ids
            for name,table in tables.items():by_name.setdefault(name,[]).append(table)
    for name,parts in by_name.items():pd.concat([p for p in parts if len(p)],ignore_index=True).to_csv(tmp/(name+".csv"),index=False)
    atomic_json(tmp/"protocol.json",{"software":{"manifest":sha(up/"MANIFEST_SHA256.csv")},"clinical_inputs":inputs})
    files=[name+".csv" for name in by_name]+["protocol.json"]
    atomic_json(tmp/"receipt.json",{"files":receipt(tmp,files)})
    tab,_=build(tmp,pd.read_csv(base/"final/paired_sensitivity.csv"))
    tab.to_csv(out/"TableS20.csv",index=False)
