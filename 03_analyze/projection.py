"""Project paired fraction changes, not differences of scalar error norms."""
import csv
import gzip
import math
import random
from itertools import product
from statistics import fmean


CELLS = ("Astro", "EndoMural", "Excit", "Inhib", "Micro", "OPC", "Oligo")
REFS = ("LIBD", "SEAAD")
METHODS = ("tmm", "marker_matched")
PAIRS = (("LIBD_MRN_minus_TMM", ("LIBD", METHODS[0]), ("LIBD", METHODS[1])),
         ("SEAAD_MRN_minus_TMM", ("SEAAD", METHODS[0]), ("SEAAD", METHODS[1])),
         ("TMM_SEAAD_minus_LIBD", ("LIBD", METHODS[0]), ("SEAAD", METHODS[0])),
         ("MRN_SEAAD_minus_LIBD", ("LIBD", METHODS[1]), ("SEAAD", METHODS[1])))
SEED = 20261202


def need(test, message):
    if not test:
        raise ValueError(message)


def rows(path):
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt", newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        cols = reader.fieldnames
        need(cols and all(cols) and len(set(cols)) == len(cols), f"Bad header: {path.name}")
        for r in reader:
            need(None not in r and None not in r.values(), f"Malformed row: {path.name}")
            yield r


def save(path, records):
    it = iter(records)
    first = next(it, None)
    need(first is not None, f"Empty result: {path.name}")
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=first, lineterminator="\n")
        w.writeheader()
        w.writerow(first)
        w.writerows(it)


def number(x):
    x = float(x)
    need(math.isfinite(x), "Nonfinite input")
    return x


def simplex(row):
    a = tuple(number(row[c]) for c in CELLS)
    need(min(a) >= 0 and abs(sum(a)-1) < 1e-6, "Invalid fraction vector (no implicit normalization)")
    return a


def residual(v, columns):
    """Residualize against an intercept and a small full-rank nuisance design."""
    def center(a):
        mu = fmean(a)
        return [i-mu for i in a]

    def subtract(a, q):
        b = math.sumprod(a, q)
        return [s-b*t for s, t in zip(a, q, strict=True)]

    target = center(v)
    basis = []
    for col in columns:
        a = center(col)
        original = math.hypot(*a)
        for _ in range(2):
            for q in basis:
                a = subtract(a, q)
        size = math.hypot(*a)
        need(size > max(1e-12, original*1e-10), "Rank-deficient nuisance covariates")
        q = [i/size for i in a]
        target = subtract(target, q)
        basis.append(q)
    return target


def weights(x, cov):
    z = residual(x, cov)
    ss = math.sumprod(z, z)
    need(ss > 1e-10 * max(1, len(x)), "Exposure not estimable")
    return [v/ss for v in z]


def quantile(s, p):
    a = sorted(s)
    h = (len(a)-1)*p
    j = int(h)
    return a[j] + (h-j)*(a[min(j+1, len(a)-1)]-a[j])


def to_rna(p, yields):
    v = [a*b for a, b in zip(p, yields, strict=True)]
    total = sum(v)
    need(total > 0, "Invalid class yields")
    return [a/total for a in v]


def clinical_summary(x, cov, contrasts, repeats):
    need(repeats >= 100, "Use at least 100 stratified bootstrap replicates")
    # One donor per sample; the same resample and refitted axis serve every comparison.
    rng = random.Random(SEED)
    groups = [[i for i,a in enumerate(x) if a==g] for g in (0,1)]
    w = weights(x,cov)
    oriented = {k:[math.sumprod(c,w) for c in cols] for k,cols in contrasts.items()}
    draws = {k:[] for k in contrasts}
    for _ in range(repeats):
        idx = [i for g in groups for i in rng.choices(g,k=len(g))]
        wb = weights([x[i] for i in idx], [[c[i] for i in idx] for c in cov])
        stacked = [0.0]*len(x)
        for i,v in zip(idx,wb):
            stacked[i] += v
        for k,cols in contrasts.items():
            draws[k].append(math.hypot(*(math.sumprod(stacked,c) for c in cols)))
    result = []
    for k,v in oriented.items():
        need(abs(sum(v)) < 1e-8, "Clinical projection failed closure")
        result.append(dict(comparison=k[0], scale=k[1], donors=len(x), norm=math.hypot(*v),
                           boot_p025=quantile(draws[k],.025), boot_p975=quantile(draws[k],.975),
                           replicates=repeats, **dict(zip(CELLS,v))))
    return result


def bench(data, out):
    draws, donors_out, summary = [], [], []
    for name, reps, methods in (("alignment",20,("count_broad","count_fixed")),
                                ("exclusion",60,("tmm","mrn","complete"))):
        grid = {}
        for r in rows(data/name/"draws.csv.gz"):
            if r["outcome"]!="null" or r["method"]=="oracle" or not r[CELLS[0]]:
                continue
            k = (r["direction"],r["method"],r["donor"],int(r["draw"]),r["probe"])
            need(k not in grid and k[0] in ("Astro","Micro") and k[1] in methods and
                 0 <= k[3] < reps and k[4] in ("baseline","measured_test"), "Invalid benchmark key")
            v = tuple(number(r[c]) for c in CELLS)
            need(abs(sum(v)) < 1e-8, "Projected error vector failed closure")
            grid[k] = v
        donors = sorted({k[2] for k in grid})
        need(len(donors)==12, "Expected the full benchmark, not the pilot")
        for dr,m in product(("Astro","Micro"),methods):
            tag = dict(benchmark=name, direction=dr, method=m)
            means, common_means, mean_vectors, n_all, n_common = [], [], [], 0, 0
            for donor in donors:
                vals, norms, common = [], [], []
                for j in range(reps):
                    k = dr,m,donor,j
                    pre,post = grid.get((*k,"baseline")),grid.get((*k,"measured_test"))
                    # The stored draw is truth minus estimate. Pre-error minus post-error = post-fit minus pre-fit.
                    v = [a-b for a,b in zip(pre,post)] if pre is not None and post is not None else None
                    nrm = math.hypot(*v) if v is not None else None
                    if v is not None:
                        vals.append(v)
                        norms.append(nrm)
                        if all((dr,t,donor,j,s) in grid for t in methods for s in ("baseline","measured_test")):
                            common.append(nrm)
                        if m in ("count_fixed","complete","mrn"):
                            need(nrm < 1e-10, "Protected arm changed: "+m)
                    draws.append(dict(**tag, donor=donor, draw=j, has_pre=int(pre is not None),
                                      has_post=int(post is not None), norm=nrm,
                                      **dict(zip(CELLS,v if v is not None else [None]*len(CELLS)))))
                need(common, f"No common-support draws for {name}/{dr}/{m}/{donor}")
                mu = fmean(norms)
                means.append(mu)
                common_means.append(fmean(common))
                mean_vectors.append(list(map(fmean,zip(*vals))))
                n_all += len(norms)
                n_common += len(common)
                donors_out.append(dict(**tag, donor=donor, planned=reps, paired=len(norms), mean_norm=mu,
                                       common_pairs=len(common),common_mean=fmean(common)))
            summary.append(dict(**tag, donors=len(donors), planned=reps*len(donors), paired=n_all,
                                unpaired=reps*len(donors)-n_all, mean_norm=fmean(means),
                                common_pairs=n_common, common_mean=fmean(common_means),
                                donor_p05=quantile(means,.05), donor_p95=quantile(means,.95),
                                **dict(zip(CELLS,map(fmean,zip(*mean_vectors))))))
    save(out/"benchmark_pairs.csv",draws)
    save(out/"benchmark_donors.csv",donors_out)
    save(out/"benchmark_summary.csv",summary)
    return summary



def clinical(p,out):
    meta=list(rows(p/"samples.csv")); ids=[r["sample_id"] for r in meta]
    x=[int(r["exposure"]) for r in meta]; cov=[[float(r[col]) for r in meta] for col in ("age","male")]
    fractions={}; yields={}
    for ref in REFS:
        info=list(rows(p/"signatures"/(ref+"_scale.csv")))
        need(tuple(r["cell"] for r in info)==CELLS,"Unmatched yield labels")
        yields[ref]=[number(r["yield"]) for r in info]
        for arm,method in zip(("A","B"),METHODS):
            P=list(rows(p/ref/(arm+".csv")))
            need([r["sample_id"] for r in P]==ids,"Wrong fraction order")
            fractions[ref,method]=list(map(simplex,P))
    contrasts={}
    for scale,y in [("nuclear",None)]+[("full_RNA_"+ref,yields[ref]) for ref in REFS]:
        for label,start,end in PAIRS:
            d=[]
            for a,b in zip(fractions[start],fractions[end],strict=True):
                if y is not None:a,b=to_rna(a,y),to_rna(b,y)
                d.append([v-u for u,v in zip(a,b)])
            contrasts[label,scale]=list(zip(*d))
    save(out/"clinical_projection.csv",clinical_summary(x,cov,contrasts,1000))

if __name__=="__main__":
    import sys
    from pathlib import Path
    mode,src,out=sys.argv[1:];{"mixtures":bench,"cortex":clinical}[mode](Path(src),Path(out))
