"""Freeze the original LIBD model. No changes to upstream data, code or submission."""
import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','GOTO_NUM_THREADS','BLIS_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import sys,hashlib,csv,json,gzip,time,subprocess
import numpy as np
from collections import Counter,defaultdict
ROOT=Path(__file__).resolve().parent;BASE=ROOT.parent
BLOOD=BASE/'blood'
sys.path[:0]=[str(BLOOD)]
SRC=Path(os.environ['NCT_CODE'])
LOCAL=Path(os.environ['NCT_WORK'])
RAW=LOCAL/'raw';PREP=LOCAL/'prepared'/'cortex';ARC=LOCAL/'results'/'cortex'/'LIBD'/'hc3'
LINUX=ARC.parent
RS=Path(os.environ.get('NCT_RSCRIPT','Rscript'))
OUT=ROOT/'outputs';TMP=ROOT/'work'
M=16161;N=288;D=10;DF=278;KINDS=['linear','logratio'];GRIDS=[2,5,21,41,101,201]
def read(f):
    with (gzip.open(f,'rt',encoding='utf-8-sig') if f.suffix=='.gz' else f.open(encoding='utf-8-sig',newline='')) as h:return list(csv.DictReader(h))
def write(f,rows,fields=None):
    with f.open('w',encoding='utf8',newline='') as h:
        w=csv.DictWriter(h,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows)
def save(name,r):
    (OUT/(name+'.json')).write_text(json.dumps(r,default=lambda v:v.item(),allow_nan=False,indent=2),encoding='utf8')
def get(name):return json.loads((OUT/(name+'.json')).read_text('utf8'))
def sha(f):
    with f.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def bh_score(s,crit):
    k=np.flatnonzero(np.sort(s)[::-1]>=crit)
    return s>=crit[k[-1]] if len(k) else np.zeros(len(s),bool)
def bh(p):
    ids=np.argsort(p)
    v=p[ids]*len(p)/np.arange(1,len(p)+1)
    ans=np.empty_like(p);ans[ids]=np.minimum.accumulate(v[::-1])[::-1].clip(max=1)
    return ans
def prob(t):
    # Two-sided Student t_278 integrates cos^277 from zero to atan(t/sqrt(df)).
    s=t/np.sqrt(DF+t*t);z=1-s*s
    v=s;h=1.;f=s.copy()
    for j in range(3,278,2):
        f=f*z
        v=(f+(j-1)*v)/j;h=h*(j-1)/j
    return (1-v/h).clip(0,1)
def check(a,b,tol=1e-8):
    e=np.max(abs(np.array(a)-np.asarray(b)));assert e<tol,e
    return float(e)
class Data:
    def __init__(self,kind='linear'):
        assert kind in KINDS
        self.kind=kind
        s=read(PREP/'samples.csv');self.samples=s
        self.ids=[r['sample_id'] for r in s]
        age,x,male=(np.array([float(v[k]) for v in s]) for k in ['age','exposure','male'])
        self.X=np.column_stack([np.ones(N),x,(age-age.mean())/age.std(),male])
        self.genes=np.array([v['gene'] for v in read(PREP/'genes.csv')])
        self.index={v:i for i,v in enumerate(self.genes)}
        assert len(self.index)==len(self.genes)==M and x.sum()==218 and len(set(self.ids))==N==len({u['subject'] for u in s})
        def frac(k):
            a=read(PREP/'LIBD'/(k+'.csv'))
            names=list(a[0])[1:]
            assert names==['Astro','EndoMural','Excit','Inhib','Micro','OPC','Oligo']
            assert [v['sample_id'] for v in a]==self.ids
            f=np.array([[float(v[n]) for n in names] for v in a])
            assert f.min()>0;check(f.sum(1),1,1e-12)
            return f
        self.A=frac('A');self.B=frac('B')
        self.Y=np.fromfile(PREP/'y.bin','<f8').reshape(N,M)
        self.Y-=self.Y.mean(axis=0)
        self.crit=np.fromfile(PREP/'critical_t.bin','<f8')
        assert len(self.crit)==M and (np.diff(self.crit)<0).all()
    def design(self,t):
        f=self.A*(1-t)+self.B*t if self.kind=='linear' else self.A*np.exp(t*np.log(self.B/self.A))
        if self.kind=='logratio':f=f/f.sum(1,keepdims=True)
        return np.column_stack((self.X,f[:,:-1]))
    def fit(self,t,ix=None):
        X=self.design(t);y=self.Y if ix is None else self.Y[:,ix]
        Q,R=np.linalg.qr(X)
        assert np.linalg.cond(R)<1e7
        w=Q@np.linalg.solve(R.T,np.eye(D)[1])
        h=(Q*Q).sum(1)
        assert np.max(h)<1
        e=Q@(Q.T@y);e-=y;np.square(e,out=e)
        b=w@y;v=(w/(1-h))**2@e
        assert np.min(v)>0
        return b,np.sqrt(v)
    def stat(self,t,ix=None):
        b,se=self.fit(t,ix);return abs(b)/se
    def mask(self,t):return bh_score(self.stat(t),self.crit)
def dirs():
    OUT.mkdir(exist_ok=True);TMP.mkdir(exist_ok=True)
    if not __debug__:raise ValueError('Assertions required')
