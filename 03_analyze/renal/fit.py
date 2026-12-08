"""Train in the original training split; fit the paired held-out renal comparison."""
import csv,gzip,json,subprocess,sys,tempfile
from collections import Counter
from pathlib import Path
import numpy as np
W=Path(__file__).resolve().parent
def wr(path,records):
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=records[0]);w.writeheader();w.writerows(records)

def cal(Xtrain,Xtest,target,weight):
    mean=weight@Xtrain;s=np.sqrt(weight@((Xtrain-mean)**2));live=s>1e-8
    if not live.any():raise ValueError('No varying training markers')
    Xtrain=Xtrain[:,live];Xtest=Xtest[:,live];mean=mean[live];s=s[live]
    tr=(Xtrain-mean)/s;te=(Xtest-mean)/s;meanY=weight@target
    b=np.linalg.solve((tr.T*weight)@tr+.1*np.eye(tr.shape[1]),(tr.T*weight)@(target-meanY))
    v=np.c_[meanY+te@b,np.zeros(len(te))];v=np.exp(v-v.max(axis=1,keepdims=True));return 100*v/v.sum(axis=1,keepdims=True),int(live.sum())

def run(prep,out,rscript):
    sm,genes,omitted=json.loads((prep/"visits.json").read_text());E=np.load(prep/"expression.npy",allow_pickle=False); ix={g:i for i,g in enumerate(genes)}; mk=list(csv.DictReader((W/'markers.csv').open()));excluded={g for v in mk for g in v['entrez'].split(';') if g}
    msets=[[ix[r['entrez']] for r in mk if int(r['unique']) and r['entrez'] in ix and int(r['rank'])%2==q] for q in (1,0)]
    assert min(map(len,msets))>=30 and not set(msets[0]).intersection(msets[1]); train=np.array([s['split']=='Training' for s in sm]);subjects=np.array([s['subject'] for s in sm]); test=~train
    assert not set(subjects[test]).intersection(subjects[train]);w=np.array([1/Counter(subjects[train])[s] for s in subjects[train]]);w/=w.sum();yy=np.array([s['cbc'] for s in sm]);target=np.log((yy[train,:2]+.5)/(yy[train,2:3]+.5))
    obs=100*yy/yy.sum(axis=1,keepdims=True);fits=[cal(E[train][:,m],E[:,m],target,w) for m in msets];pred=[p for p,n in fits];pairs=[]
    for subject in sorted(set(subjects[test])):
        ids=np.flatnonzero(subjects==subject);state=np.array([sm[i]['renal'] for i in ids]);
        if set(state)!={0,1}:continue
        pair=[min(ids[state==k],key=lambda i:sm[i]['visit']) for k in (0,1)];pairs.append(pair)
    pairs=np.array(pairs); neg,pos=pairs.T;assert len(set(subjects[neg]))==len(pairs) and min(len(pairs),len(set(subjects[train])))>6
    delta=[v[pos]-v[neg] for v in (obs,*pred)];D,A,B=delta;norm=lambda x:np.linalg.norm(x,axis=-1)
    def metrics(c,a,b):
        ac,bc,ab=[norm(i.mean(axis=-2)) for i in (a-c,b-c,a-b)];return np.stack([ac,bc,ab,np.minimum(ac,bc)-ab],axis=-1)
    base=metrics(D,A,B);rng=np.random.default_rng(6539107);take=rng.integers(0,len(D),size=(2000,len(D)));b=metrics(D[take],A[take],B[take]);ci=np.quantile(b,[.025,.975],axis=0)
    # Norms near zero have a boundary. Only the predeclared paired margin receives a percentile interval.
    wr(out/'renal_discrepancy.csv',[dict(contrast=k,n_pairs=len(D),estimate_pp=v,lo_pp=ci[0,i] if i==3 else '',hi_pp=ci[1,i] if i==3 else '') for i,(k,v) in enumerate(zip(['A-CBC','B-CBC','A-B','min_to_CBC_minus_between_RNA'],base))]); wr(out/'renal_signed.csv',[dict(input=k,N=v[:,0].mean(),L=v[:,1].mean(),M=v[:,2].mean()) for k,v in zip(('CBC','A','B'),delta)])
    wt=np.array([1/Counter(subjects[test])[p] for p in subjects[test]]);wt/=wt.sum()
    desc=dict(training_subjects=len(set(subjects[train])),training_visits=int(train.sum()),heldout_subjects=len(set(subjects[test])),heldout_visits=int(test.sum()),switchers=len(D),markers=list(map(len,msets)),different_batch=sum(sm[i]['batch']!=sm[j]['batch'] for i,j in pairs),
              positive_later=sum(int(sm[j]['visit']>sm[i]['visit']) for i,j in pairs),steroids_changed=sum(any(sm[i][k]!=sm[j][k] for k in ('oral','iv')) for i,j in pairs),omitted=omitted,
              varying_training_markers=[n for p,n in fits],overall_patient_weighted_RMSE_pp=[float(np.sqrt(wt@(((v[test]-obs[test])**2).mean(axis=1)))) for v in pred],gene_family=sum(g not in excluded for g in genes))
    (out/'renal_facts.json').write_text(json.dumps(desc,indent=2));np.savetxt(out/'renal_pair_compositions.csv',np.column_stack(delta),delimiter=',',header='CBC_N,CBC_L,CBC_M,A_N,A_L,A_M,B_N,B_L,B_M',comments='')
    # Keep genes as the unit: combine all uniquely annotated probes before inference.
    fam=[j for j,g in enumerate(genes) if g not in excluded];Y=E[pos][:,fam]-E[neg][:,fam];assert not set(fam).intersection(set(msets[0]+msets[1]))
    with gzip.open(out/'renal_paired_expression.csv.gz','wt',newline='') as f:
        q=csv.writer(f);q.writerow(['entrez']+[f'pair{i+1}' for i in range(len(D))]);q.writerows([genes[j],*v] for j,v in zip(fam,Y.T))
    coefs=[]
    for u in delta:
        design=np.column_stack([np.ones(len(u)),u[:,:2]]);assert np.linalg.matrix_rank(design)==3;coefs.append((np.linalg.pinv(design)@Y)[0])
    np.savetxt(out/'renal_check_beta.csv.gz',np.column_stack(coefs),delimiter=',');subprocess.run([rscript,'--vanilla',str(W/'renal_check.R'),str(out)],check=True)
    with tempfile.TemporaryDirectory() as tmp:
        td=Path(tmp);wr(td/'samples.csv',[dict(subject=s['subject'],visit=s['visit'],split=s['split'],renal=s['renal'],N=s['cbc'][0],L=s['cbc'][1],M=s['cbc'][2]) for s in sm])
        for z,mi,prediction in zip('AB',msets,pred):
            np.savetxt(td/(z+'.csv'),E[:,mi],delimiter=',');np.savetxt(td/(z+'_prediction.csv'),prediction,delimiter=',')
        np.savetxt(td/'draws.csv',take+1,fmt='%d',delimiter=',')
        subprocess.run([rscript,'--vanilla',str(W/'renal_pipeline_check.R'),str(td),str(out)],check=True)
    print(desc,base,ci,flush=True)


if __name__=="__main__":run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3])
