"""Count model extracted from the frozen NormCouple-Tx research kernels."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import softmax
from scipy.stats import rankdata

import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"02_preprocess"))
from pseudobulk_identity import verify

DEFINITIONS = Path(__file__).resolve().parent / "panel"
CLASSES = ("Astro", "EndoMural", "Excit", "Inhib", "Micro", "OPC", "Oligo")
DIRECTIONS = ("Astro", "Micro")
N = 80
SEED = 2026112107
GAMMA = 0.94339016910671658

def panels():
    frame = pd.read_csv(DEFINITIONS / 'fixed_marker_panels.csv')
    marker = frame[(frame.reference == 'LIBD') & (frame.target == 'GSE174367')].copy()
    ids = pd.read_csv(DEFINITIONS / 'complete_test_gene_families.csv')
    test = ids[(ids.reference_source == 'LIBD') & (ids.role == 'test') & ids.included].gene_id.tolist()
    if (len(test) != 100 or len(set(test)) != 100 or marker.gene_id.duplicated().any()
            or set(test) & set(marker.gene_id) or set(marker.marker_class) != set(range(1, 8))):
        raise ValueError('Invalid fixed LIBD external panels')
    return test, marker


def training_inputs(path, test, marker):
    verify(path)
    with np.load(path, allow_pickle=False) as z:
        raw, genes, groups = (z[k] for k in ('counts', 'genes', 'groups'))
    g = pd.Index(genes)
    if raw.shape != (58721, 126) or not g.is_unique or not np.issubdtype(raw.dtype, np.integer) or (raw < 0).any():
        raise ValueError('Invalid pseudobulk matrix')
    if int(raw.sum()) != 593946945:
        raise ValueError('Unexpected retained UMI total')
    pairs = [tuple(str(k).split('|')) for k in groups]
    if len(set(pairs)) != len(pairs) or any(len(k) != 2 or k[1] not in CLASSES for k in pairs):
        raise ValueError('Invalid donor/class inventory')
    # Freeze the split before looking at any holdout outcomes.
    donors = sorted({k[0] for k in pairs})
    train, validation = donors[::3], [x for x in donors if x not in donors[::3]]
    if len(train) != 6 or len(validation) != 12:
        raise ValueError('The protocol requires 6 reference and 12 held-out donors')
    order = {k: i for i, k in enumerate(pairs)}
    columns = np.array([[order[(donor, c)] for c in CLASSES] for donor in donors])
    if (raw.sum(0) == 0).any():
        raise ValueError('An empty donor/class library cannot form a profile')
    p = raw[:, columns].transpose(1, 2, 0).astype(float)
    p /= p.sum(-1, keepdims=True)
    ref = p[[donors.index(k) for k in train]]
    # A fixed analysis universe keeps the fit economical. All remaining reads
    # still contribute to the observed totals through a multinomial remainder.
    abundance = ref.mean((0, 1))
    common = np.flatnonzero((ref > 0).mean((0, 1)) >= .75)
    common = common[np.lexsort((genes[common], -abundance[common]))[:2048]]
    marker_index, test_index = g.get_indexer(marker.gene_id), g.get_indexer(test)
    if (marker_index < 0).any() or (test_index < 0).any():
        raise ValueError('Frozen marker and test IDs must be present')
    universe = np.unique(np.r_[common, marker_index, test_index])
    mark = np.searchsorted(universe, marker_index)
    test_rows = np.searchsorted(universe, test_index)
    return dict(held=validation, ref=ref.mean(0)[:, universe],
                profile=p[[donors.index(k) for k in validation]][:, :, universe],
                groups=CLASSES, genes=genes[universe], mark=mark,
                owners=marker.marker_class.to_numpy(int)-1, test=test_rows)


def tmm_denominator(counts, total):
    """Weighted TMM with edgeR's reference, trimming and geometric centering rules."""
    a, d = np.asarray(counts, float), np.asarray(total, float)
    if a.ndim != 2 or d.shape != (len(a),) or not np.isfinite(a).all() or (a < 0).any() or (d <= 0).any():
        raise ValueError('TMM needs nonnegative counts and strictly positive library sizes')
    a = a[:, np.any(a > 0, axis=0)]
    if a.shape[1] == 0 or len(d) == 1:
        return d.copy()
    x = a / d[:, None]
    upper = np.quantile(x, .75, axis=1)
    j = np.argmax(np.sqrt(a).sum(1)) if np.median(upper) < 1e-20 else np.argmin(abs(upper - upper.mean()))
    with np.errstate(divide='ignore', invalid='ignore'):
        m = np.log2(x / x[j])
        avg = (np.log2(x) + np.log2(x[j])) / 2
        var = (1-x)/a + (1-x[j])/a[j]
    valid = np.isfinite(m) & np.isfinite(avg) & (avg > -1e10)
    mc = rankdata(np.where(valid, m, np.nan), axis=1, nan_policy='omit')
    ac = rankdata(np.where(valid, avg, np.nan), axis=1, nan_policy='omit')
    n = valid.sum(1, keepdims=True)
    ml, al = np.floor(.3*n) + 1, np.floor(.05*n) + 1
    keep = valid & (mc >= ml) & (mc <= n + 1 - ml) & (ac >= al) & (ac <= n + 1 - al)
    w = np.divide(1., var, out=np.zeros_like(var), where=keep & (var > 0))
    log_f = np.divide((np.where(keep, m, 0) * w).sum(1), w.sum(1),
                      out=np.zeros(len(d)), where=w.sum(1) > 0)
    log_f[np.max(np.abs(np.where(valid, m, 0)), axis=1) < 1e-6] = 0
    return d * np.exp2(log_f - log_f.mean())


def marker_prediction(markers, den, ref, owners, marker_scaled=False):
    den, reference = np.asarray(den, float), np.asarray(ref, float)
    if not np.isfinite(den).all() or (den <= 0).any():
        return np.full((len(markers), len(reference)), np.nan)
    scale = 1e6
    class_mass = reference.sum(1)
    if marker_scaled:
        scale *= class_mass.mean()
        reference = reference / class_mass[:, None]
    a = np.log2(1 + markers / den[:, None] * scale)
    b = np.log2(1 + reference * scale)
    score = np.column_stack([(a[:, owners == k] - b[k, owners == k]).mean(1)
                             for k in range(len(reference))]) * np.log(2) / GAMMA
    if marker_scaled:
        score -= np.log(class_mass)
    return softmax(score, axis=1)


def prediction(counts, total, model):
    mark, test = model['mark'], model['test']
    markers = counts[:, mark]
    include = np.ones(counts.shape[1], dtype=bool)
    include[test] = False
    dd = dict(tmm=tmm_denominator(counts, total),
              complete=tmm_denominator(counts[:, include], total - counts[:, test].sum(1)),
              mrn=markers.sum(1))
    rf = model['ref'][:, mark]
    return {k: marker_prediction(markers, d, rf, model['owners'], k == 'mrn') for k, d in dd.items()}


def paired_draw(model, donor_index, rep, direction):
    profile = model['profile'][donor_index]
    rng = np.random.default_rng(np.random.SeedSequence([SEED, donor_index, rep, DIRECTIONS.index(direction)]))
    exposure = np.r_[np.zeros(N//2), np.ones(N//2)]
    mix = rng.dirichlet(np.array([.14,.05,.32,.15,.08,.06,.20]) * 45, size=N)
    mix[:, model['groups'].index(direction)] *= np.exp(exposure)
    mix /= mix.sum(1, keepdims=True)
    expected = mix @ profile
    pr = np.column_stack([expected, np.maximum(1-expected.sum(1), 0)])
    pr /= pr.sum(1, keepdims=True)
    depth = np.rint(rng.lognormal(np.log(50000), .38, N)).astype(int)
    raw = np.array([rng.multinomial(d, p) for d,p in zip(depth,pr)])[:, :-1]
    test = model['test']
    nuisance = .25 * mix @ np.log2(1+profile[:, test]*1e6)
    noise = rng.normal(0,.25,(N,len(test)))
    truth = np.zeros(len(test)); truth[:20] = .25
    base = dict(p=mix, group=exposure, nuisance=nuisance, noise=noise)
    scenarios = dict(null=dict(base, truth=np.zeros(len(test)), y=nuisance+noise),
                     sparse=dict(base, truth=truth, y=nuisance+noise+exposure[:, None]*truth))
    active = exposure == 1
    # The donor-weighted technical fold vector is fixed across all simulations.
    measured = raw.copy()
    measured[np.ix_(active,test)] = np.rint(raw[np.ix_(active,test)] * model['fold'][None,:]).astype(int)
    return raw, depth, scenarios, {
        'baseline': (raw, depth),
        'measured_test': (measured, depth + (measured-raw).sum(1)),
    }


def mixture(counts, reference, panel, tol=2e-5, iterations=250):
    """Fit panel-conditional multinomial weights, then correct for panel mass."""
    x = np.asarray(counts, float)[:, panel]
    p = np.asarray(reference, float)[:, panel]
    if (not np.isfinite(x).all() or not np.isfinite(p).all() or (x < 0).any() or (p < 0).any()
            or p.shape[1] < p.shape[0] or (p.sum(1) <= 0).any()):
        raise ValueError('Invalid count mixture or incomplete panel')
    support = x.sum(1) > 0
    answer = np.full((len(x), len(p)), np.nan)
    if not support.any():
        return answer
    x = x[support] / x[support].sum(1, keepdims=True)
    mass = p.sum(1)
    q = (p + 1e-12) / (mass[:, None] + p.shape[1] * 1e-12)
    weights = np.full((len(x), len(p)), 1 / len(p))
    active = np.arange(len(x))

    def update(w, data):
        gradient = (data / (w @ q)) @ q.T
        next_w = w * gradient
        return next_w / next_w.sum(1, keepdims=True), gradient.max(1) - 1

    for _ in range(iterations):
        data, w = x[active], weights[active]
        first, gap = update(w, data)
        stop = gap <= tol
        if stop.any():
            active, w, data, first = active[~stop], w[~stop], data[~stop], first[~stop]
        if not len(active):
            break
        second, _ = update(first, data)
        # Extrapolate the EM step; keep it only when it improves the objective.
        r = first - w
        v = second - first - r
        a = np.sqrt((r*r).sum(1) / np.maximum((v*v).sum(1), 1e-30)).clip(1, 50)[:, None]
        trial = np.maximum(w + 2*a*r + a*a*v, 1e-14)
        trial /= trial.sum(1, keepdims=True)
        good = (data * np.log(trial @ q)).sum(1) >= (data * np.log(second @ q)).sum(1)
        chosen = np.where(good[:, None], trial, second)
        weights[active] = update(chosen, data)[0]
    _, gap = update(weights, x)
    corrected = weights / mass
    answer[support] = np.where((gap <= tol)[:, None], corrected / corrected.sum(1, keepdims=True), np.nan)
    return answer


def bh(p):
    p=np.asarray(p,float);ok=np.isfinite(p)
    if ((p[ok]<0)|(p[ok]>1)).any():raise ValueError("Invalid p value")
    fill=np.where(ok,p,1.0);order=np.argsort(fill,kind="stable");q=np.empty_like(fill)
    q[order]=np.minimum.accumulate((fill[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1].clip(0,1);q[~ok]=np.nan
    return q


def column_space(a):
    a = np.asarray(a, float)
    if not a.size:
        return np.empty((a.shape[0], 0)), np.array([])
    u, s, _ = np.linalg.svd(a, full_matrices=False)
    rank = int((s > max(1e-12, s[0] * 1e-10)).sum()) if len(s) else 0
    return u[:, :rank], s


def fit_hc3(y, exposure, props=None, covariates=None, rule="adaptive"):
    y = np.asarray(y, float)
    x = np.asarray(exposure, float)
    n, g = y.shape
    out = dict(beta=np.full(g, np.nan), se=np.full(g, np.nan),
               good=np.zeros(g, bool), basic=False, reason="", df=np.nan,
               leverage=np.nan, condition=np.nan, composition_rank=0,
               nuisance_rank=0, exposure_r2=np.nan, exposure_residual_ss=np.nan,
               exposure_estimable=False, weights=np.full(n, np.nan),
               residualized_exposure=np.full(n, np.nan))
    if not np.isfinite(y).all() or not np.isfinite(x).all():
        out["reason"] = "nonfinite_outcome_or_exposure"
        return out
    pieces = [np.ones((n, 1))]
    if covariates is not None:
        c = np.asarray(covariates, float)
        if not np.isfinite(c).all():
            out["reason"] = "nonfinite_covariates"
            return out
        pieces.append(c)
    if props is not None:
        if not np.isfinite(props).all():
            out["reason"] = "proportion_estimation_failed"
            return out
        pc, _ = column_space(props - np.mean(props, 0))
        out["composition_rank"] = pc.shape[1]
        pieces.append(pc)
    u, _ = column_space(np.column_stack(pieces))
    out["nuisance_rank"] = u.shape[1]
    z = x - u @ (u.T @ x)
    zz = float(z @ z)
    centered = float(np.sum((x - x.mean()) ** 2))
    out.update(exposure_residual_ss=zz, residualized_exposure=z,
               exposure_r2=1 - zz / centered if centered > 0 else np.nan)
    out["exposure_estimable"] = centered > 0 and zz > max(1e-12, centered * 1e-10)
    if props is not None and rule == "full_six" and pc.shape[1] != 6:
        out["reason"] = "composition_rank_below_six"
        return out
    if centered == 0 or zz <= max(1e-12, centered * 1e-10):
        out["reason"] = "exposure_not_estimable"
        return out
    out["exposure_estimable"] = True
    df = n - u.shape[1] - 1
    hat = np.sum(u * u, 1) + z * z / zz
    out.update(df=df, leverage=float(hat.max()),
               condition=float(np.linalg.cond(np.column_stack([u, x]))))
    if df < 2 or hat.max() >= 1 - 1e-9:
        out["reason"] = "HC3_not_estimable"
        return out
    w = z / zz
    beta = w @ y
    residual = y - u @ (u.T @ y) - z[:, None] * beta
    se = np.sqrt(np.sum((w[:, None] * residual / (1 - hat[:, None])) ** 2, 0))
    good = np.isfinite(beta) & np.isfinite(se) & (se > 1e-12)
    out.update(beta=beta, se=se, good=good, basic=True, weights=w,
               reason="" if good.all() else "gene_SE_unavailable")
    return out


def evaluate(data, props, rule="full_six", reason=""):
    fit = fit_hc3(data["y"], data["group"], props, rule=rule)
    valid = fit["good"] & fit["basic"]
    truth = data["truth"]
    null = truth == 0
    p = np.ones(len(truth))
    p[valid] = 2 * stats.t.sf(abs(fit["beta"][valid] / fit["se"][valid]), fit["df"])
    q = bh(p)
    hit = valid & (q <= .05)
    covered = valid & (abs(fit["beta"] - truth) <= stats.t.ppf(.975, fit["df"]) * fit["se"])
    leakage = fit["weights"] @ data["nuisance"]
    noise = fit["weights"] @ data["noise"]
    error = float(np.max(abs(fit["beta"][valid] - truth[valid] - leakage[valid] - noise[valid]))) if valid.any() else np.nan
    if valid.any() and error > 1e-7 * (1 + abs(fit["beta"][valid]).max()):
        raise ValueError("FWL identity failed")
    avg = lambda v, mask: float(np.mean(v[mask])) if mask.any() else np.nan
    row = dict(availability=float(valid.mean()), fdp=float(np.sum(hit & null) / max(1, hit.sum())),
               any_false=float(np.any(hit & null)), power=float(np.sum(hit & ~null) / np.sum(~null)) if (~null).any() else np.nan,
               coverage=avg(covered, valid), delivered_coverage=float(covered.mean()),
               null_coverage=avg(covered, valid & null), null_delivered_coverage=avg(covered, null),
               bias=avg(fit["beta"] - truth, valid), abs_leakage=avg(abs(leakage), valid),
               proportion_rmse=float(np.sqrt(np.mean((props - data["p"]) ** 2))) if props is not None and np.isfinite(props).all() else np.nan,
               mean_se=avg(fit["se"], valid), identity_error=error,
               reason=";".join(t for t in (reason, fit["reason"]) if t),
               design_condition_number=fit["condition"],
               **{k: fit[k] for k in ("composition_rank", "nuisance_rank", "exposure_r2", "exposure_residual_ss", "exposure_estimable", "df", "leverage")})
    arrays = dict(truth=truth, beta=np.where(valid, fit["beta"], np.nan), se=np.where(valid, fit["se"], np.nan),
                  leakage=np.where(valid, leakage, np.nan), noise_projection=np.where(valid, noise, np.nan),
                  available=valid.astype(float), covered=covered.astype(float), p=p, q=q)
    return row, arrays, fit
