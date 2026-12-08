"""All-gene independent NB likelihood maxima, conditional on edgeR's dispersion and QL moderation."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import csv,gzip,subprocess,sys
from pathlib import Path
import numpy as np

W=Path(__file__).resolve().parent
def rows(p):
    with (gzip.open(p,'rt',newline='') if p.suffix=='.gz' else p.open(newline='')) as f:return list(csv.DictReader(f))
def solve(Y,D,off,phi):
    Q=np.linalg.qr(D,mode='reduced')[0];a=1/phi;v0=off+np.log(phi)
    def loss(t):return np.sum(Y*np.logaddexp(0,-t)+a*np.logaddexp(0,t),axis=1)
    b=(np.log(Y+.5)-off)@Q
    for it in range(200):
        v=b@Q.T+v0;p=np.exp(-np.logaddexp(0,-v));q=np.exp(-np.logaddexp(0,v));g=(p*a-Y*q)@Q
        err=np.abs(g).max(axis=1); active=err>2e-7
        if not active.any():break
        h=(Y+a)*p*q;hh=np.einsum('gi,ij,ik->gjk',h,Q,Q,optimize=True);step=np.linalg.solve(hh,g[:,:,None])[:,:,0]
        step[~active]=0.;step_q=step@Q.T; old=loss(v);t=np.ones(len(Y))
        for j in range(42):
            large=loss(v-t[:,None]*step_q)>old+5e-12*(1+np.abs(old));
            if not large.any():break
            t[large]/=2
        b-=t[:,None]*step
    if err.max()>2e-6:raise ArithmeticError(f'NB score did not converge: {err.max()}')
    return loss(b@Q.T+v0),b@Q.T+off,float(err.max())

def main():
    rawdir,pr,out=map(Path,sys.argv[1:4]);rscript=sys.argv[4];diag=out/'native'
    subprocess.run([rscript,'--vanilla',str(W/'ql.R'),str(rawdir),str(pr),str(diag),*sys.argv[5:]],check=True)
    den={r['sample_id']:float(r['TMM_effective_library']) for r in rows(pr/'denominators.csv')};lanes=rows(pr/'analyzed_lanes.csv')
    raw=rawdir/'GSE112087_counts-matrix-EnsembIDs-GRCh37.p10.txt.gz';wanted={r['gene'] for r in rows(diag/'ql_all59_genes.csv')};collapsed={}
    names=sorted(den);groups={s:[r['lane'] for r in lanes if r['donor_id']==s] for s in names}
    with gzip.open(raw,'rt',newline='') as f:
        reader=csv.reader(f,delimiter='\t'); hdr=next(reader);ix=np.array([[hdr.index(k)-1 for k in groups[s]] for s in names]);assert ix.shape==(59,2) and len(set(ix.ravel()))==118
        for row in reader:
            if row[0] in wanted:collapsed[row[0]]=np.array(row[1:],int)[ix].sum(axis=1)
    assert set(collapsed)==wanted
    for cohort in ('all59','shared_flowcell47'):
        loc=pr/cohort;sm=rows(loc/'samples.csv');sid=[r['sample_id'] for r in sm];ix=[names.index(s) for s in sid];off=np.log([den[s] for s in sid]); covs=['exposure']+[k for k in sm[0] if k.startswith('cov_')]
        for arm,variant in enumerate('ab',start=1):
            ff=rows(loc/f'fractions_{variant}.csv');assert sid==[r['sample_id'] for r in ff];fc=list(ff[0])[1:-1]
            D=np.column_stack([np.ones(len(sid)),*[np.array([float(r[k]) for r in sm]) for k in covs],*[np.array([float(r[k]) for r in ff]) for k in fc]])
            A=rows(diag/f'nb_{cohort}_{arm}.csv.gz');ids=[r['gene'] for r in A];Y=np.stack([collapsed[g][ix] for g in ids]);alpha=float(A[0]['phi']);assert len({r['phi'] for r in A})==1
            # NB log-likelihood saturated at mean y; use saturated-loss difference to calculate native nbinom log likelihood without a shared optimizer.
            fitout=out/f'nb_{cohort}_{arm}.csv.gz'
            with gzip.open(fitout,'wt',newline='') as f:
                w=csv.writer(f);w.writerow(['gene','LR','native_F_times_scale','scale','df','native_p','full_deviance','null_deviance','native_dev_full','native_dev_null','NB_score_max_batch'])
                for start in range(0,len(A),256):
                    y=Y[start:start+256];d1,eta1,e1=solve(y,D,off,alpha);d0,eta0,e0=solve(y,np.delete(D,1,axis=1),off,alpha)
                    ypos=np.maximum(y,1);sat=np.where(y>0,y*np.log1p(1/(alpha*ypos)),0)+np.log1p(alpha*y)/alpha
                    sat=sat.sum(axis=1); dev1=2*(d1-sat);dev0=2*(d0-sat);lr=2*(d0-d1)
                    if min(lr)<-5e-7:raise ArithmeticError('Full fit inferior to null')
                    for j,r in enumerate(A[start:start+len(y)]):
                        w.writerow([r['gene'],max(0,lr[j]),r['native_LR'],r['scale'],r['df'],r['p'],dev1[j],dev0[j],r['dev_full'],r['dev_null'],max(e0,e1)])
            print(cohort,arm,'converged for',len(A),'genes',flush=True)
    subprocess.run([rscript,'--vanilla',str(W/'nb_summary.R'),str(out)],check=True)
if __name__=='__main__':main()
