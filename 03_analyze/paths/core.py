"""Identical full-family point fits for the five arms."""
import os
for key in ("OPENBLAS_NUM_THREADS", "GOTO_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import csv
import sys
import numpy as np

EPS = np.finfo(float).eps

def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def write(path, rows, fields=None):
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields or list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def step(abs_t, critical):
    # Same df for the entire family, so sorting |t| is the reverse of sorting p.
    ranks = np.flatnonzero(np.sort(abs_t)[::-1] >= critical)
    return abs_t >= critical[ranks[-1]] if ranks.size else np.zeros(abs_t.size, dtype=bool)

class Model:
    def __init__(self, f, reference):
        if sys.flags.optimize or sys.version_info[:3] != (3, 12, 14) or np.__version__ != "2.3.5":
            raise RuntimeError("Use non-optimized Python 3.12.14 and NumPy 2.3.5.")
        s = read(f/"samples.csv")
        self.genes = [r["gene"] for r in read(f/"genes.csv")]
        ids = [r["sample_id"] for r in s]
        age, male, x = (np.array([float(r[c]) for r in s]) for c in ("age","male","exposure"))
        C = np.c_[np.ones(len(s)), x, (age-age.mean())/age.std(), male]
        self.nc = C.shape[1]
        assert len(set(ids)) == len({r["subject"] for r in s}) == 288 and x.sum() == 218
        fs = [read(f/reference/(name+".csv")) for name in ("A","B")]
        cols = list(fs[0][0])[1:]
        assert cols == list(fs[1][0])[1:] and len(cols) == 7
        assert all([r["sample_id"] for r in rows] == ids for rows in fs)
        A,B = [np.array([[float(r[k]) for k in cols] for r in rows]) for rows in fs]
        assert min(A.min(),B.min()) >= 0 and max(abs(A.sum(1)-1).max(),abs(B.sum(1)-1).max()) < 1e-8
        self.D = np.c_[C,A[:,:-1]]
        self.E = np.c_[np.zeros_like(C),(B-A)[:,:-1]]
        raw = np.fromfile(f/"y.bin",dtype="<f8").reshape(len(ids),len(self.genes))
        assert raw.shape == (288,16161) and len(set(self.genes)) == 16161 and np.all(np.isfinite(raw))
        assert np.all(raw.max(0) > raw.min(0)), "This locked cohort should have no structurally constant response"
        self.Y = raw - raw.mean(0)
        self.yn = np.linalg.norm(self.Y,axis=0)
        self.crit = np.fromfile(f/"critical_t.bin",dtype="<f8")
        assert np.all(np.diff(self.crit)<0) and 1.9 < self.crit[-1] < 2.1 and self.crit.shape == (len(self.genes),)
        self.pad = 256*EPS*(1+self.crit)
        self.probes = np.unique(np.linspace(0,len(self.genes)-1,33,dtype=int))

    def statistic(self,t):
        Q,R = np.linalg.qr(self.D+t*self.E,mode="reduced")
        assert np.linalg.cond(R)<1e9
        ex = np.zeros(R.shape[0]); ex[1]=1.
        row = np.linalg.solve(R.T,ex)
        weights = Q@row
        h = (Q**2).sum(1)
        assert h.max()<1-1e-10
        qty = Q.T@self.Y
        residual = self.Y-Q@qty
        np.square(residual,out=residual)
        se = np.sqrt(((weights/(1-h))**2)@residual)
        assert se.min()>EPS and np.all(np.isfinite(se))
        return abs(row@qty)/se

class Tracker:
    def __init__(self,model):
        self.model=model
        n=len(model.genes)
        self.yes=np.full(n,np.nan); self.no=self.yes.copy()
        self.baseline=None
        self.end=None
        self.times=set()

    def fit(self,t):
        if t in self.times:return
        hit=step(self.model.statistic(t),self.model.crit)
        self.yes[np.isnan(self.yes)&hit]=t
        self.no[np.isnan(self.no)&~hit]=t
        if t==0:self.baseline=hit.copy()
        if t==1:self.end=hit.copy()
        self.times.add(t)

    def flips(self):
        return np.isfinite(self.yes)&np.isfinite(self.no)

def observed_grid(model,k):
    tr=Tracker(model)
    for j in range(k):tr.fit(j/(k-1))
    assert tr.baseline is not None and tr.end is not None
    return tr
