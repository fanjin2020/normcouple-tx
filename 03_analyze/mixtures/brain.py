"""The two full, fixed-response count benchmarks with the archived donor and draw protocol."""
import csv
import gzip
from contextlib import nullcontext
from itertools import product

import numpy as np
import pandas as pd
from scipy import stats

from .count_model import DIRECTIONS, evaluate, mixture, paired_draw, panels, prediction, training_inputs


def donor_ci(values):
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    n = len(v)
    if n < 2:
        return n, float(v[0]) if n else np.nan, np.nan, np.nan
    mu = v.mean()
    width = stats.t.ppf(.975, n - 1) * v.std(ddof=1) / np.sqrt(n)
    return n, mu, mu - width, mu + width


def aggregate(out, rows, methods):
    a = pd.DataFrame(rows)
    a.to_csv(out / "draws.csv.gz", index=False)
    keys = ["direction", "probe", "outcome", "method"]
    metrics = [c for c in a if c not in keys + ["donor", "draw"]]
    donors = a.groupby(keys + ["donor"])[metrics].mean().reset_index()
    donors.to_csv(out / "donors.csv", index=False)
    summary = [
        [*k, m, *donor_ci(g[m])] for k, g in donors.groupby(keys) for m in metrics
    ]
    s = pd.DataFrame(summary, columns=keys + ["metric", "n_finite_donors", "mean", "donor_low", "donor_high"])
    s.to_csv(out / "summary.csv", index=False)
    paired = []
    for k, g in donors.groupby(keys[:3]):
        if k[1]=="truth":continue
        for m in metrics:
            v = g.pivot(index="donor", columns="method", values=m)
            paired.append([*k, *methods[:2], m, *donor_ci(v[methods[0]] - v[methods[1]])])
    pd.DataFrame(paired, columns=keys[:3] + [
        "method", "minus", "metric", "n_paired_donors", "mean", "donor_low", "donor_high",
    ]).to_csv(out / "paired.csv", index=False)
    return s


def rank_scores(score, event):
    x, y = np.asarray(score, float), np.asarray(event, bool)
    p, n = y.sum(), (~y).sum()
    if not p or not n or not np.isfinite(x).all():
        return np.nan, np.nan
    auc = (stats.rankdata(x)[y].sum() - p * (p + 1) / 2) / (p * n)
    k = np.argsort(-x, kind="stable")
    ends = np.flatnonzero(np.r_[x[k][:-1] != x[k][1:], True])
    tp = np.cumsum(y[k])[ends]
    return auc, np.sum(np.diff(np.r_[0, tp]) / p * tp / (ends + 1))


def unit(m, donor, direction, rep, aligned):
    _, _, outcomes, probes = paired_draw(m, donor, rep, direction)
    te, fm = m["test"], m["mark"]
    methods = ("count_broad", "count_fixed") if aligned else ("complete", "tmm", "mrn")
    gamma = .25 * np.log2(1 + 1e6 * m["ref"][:, te])
    base, fractions = {}, {}
    records, genes = [], []
    for probe, (counts, total) in probes.items():
        if aligned:
            P = {"count_broad": mixture(counts, m["ref"], np.union1d(te, fm)),
                 "count_fixed": mixture(counts, m["ref"], fm) if probe == "baseline" else fractions["count_fixed"]}
            if probe != "baseline" and not np.array_equal(counts[:, fm], probes["baseline"][0][:, fm]):
                raise ValueError("The test-only intervention changed marker counts")
        else:
            P = prediction(counts, total, m)
        for method in methods:
            pi = P[method]
            if probe == "baseline":
                fractions[method] = pi
            if probe != "baseline" and method in ("complete", "mrn", "count_fixed"):
                if not np.allclose(pi, fractions[method], atol=1e-12, rtol=0, equal_nan=True):
                    raise ValueError("The test-only intervention changed a protected estimator")
            for outcome, ds in outcomes.items():
                rec, ar, fit = evaluate(ds, pi)
                if probe == "baseline":
                    base[method, outcome] = ar, fit
                a0, f0 = base[method, outcome]
                row = dict(donor=m["held"][donor], direction=direction, draw=rep, outcome=outcome,
                           method=method, probe=probe, fdp=rec["fdp"], power=rec["power"],
                           availability=rec["availability"], rmse=rec["proportion_rmse"],
                           delta_norm=np.nan,common_axis_error_norm=np.nan, paired_composition_rms=np.nan,
                           paired_noise_rms=np.nan, beta_shift_rms=np.nan, crossings=np.nan)
                if aligned:
                    row.update(dict.fromkeys(
                        ("score_spearman", "score_auc", "score_ap", "threshold_auc", "threshold_ap"), np.nan
                    ))
                if fit["basic"]:
                    z = ds["group"] - ds["group"].mean()
                    common_axis = (ds["p"] - pi).T @ (z / (z @ z))
                    row["common_axis_error_norm"] = np.linalg.norm(common_axis)
                    row["delta_norm"]=np.linalg.norm((ds["p"]-pi).T@fit["weights"])
                    if outcome=="null":row.update(dict(zip(m["groups"],common_axis,strict=True)))
                ok = (ar["available"] > 0) & (a0["available"] > 0)
                if ok.any():
                    dw = fit["weights"] - f0["weights"]
                    delta = (ar["beta"] - a0["beta"])[ok]
                    comp, noise = dw @ ds["nuisance"][:, ok], dw @ ds["noise"][:, ok]
                    if not np.allclose(comp + noise, delta, atol=1e-9, rtol=1e-9):
                        raise ValueError("The signed shifts failed the paired identity")
                    q0, q1 = a0["q"][ok], ar["q"][ok]
                    event = (q0 <= .05) != (q1 <= .05)
                    row.update(paired_composition_rms=np.sqrt(np.mean(comp**2)),
                               paired_noise_rms=np.sqrt(np.mean(noise**2)),
                               beta_shift_rms=np.sqrt(np.mean(delta**2)), crossings=int(event.sum()))
                    if probe != "baseline" and aligned:
                        predicted = dw @ fractions[method] @ gamma[:, ok]
                        se = a0["se"][ok]
                        row["score_auc"], row["score_ap"] = rank_scores(abs(predicted) / se, event)
                        row["threshold_auc"], row["threshold_ap"] = rank_scores(-abs(q0 - .05), event)
                        if len(delta) > 2 and np.ptp(delta) > 1e-12 and np.ptp(predicted) > 1e-12:
                            row["score_spearman"] = stats.spearmanr(predicted, delta).statistic
                        genes.extend([m["held"][donor], direction, rep, outcome, method, *r] for r in
                                     zip(m["genes"][te][ok], ds["truth"][ok] == 0, delta, comp, noise, predicted, se, q0, q1, event))
                records.append(row)
    ds=outcomes["null"]
    observed,_,_=evaluate(ds,ds["p"])
    records.append(dict(donor=m["held"][donor],direction=direction,draw=rep,outcome="null",method="oracle",probe="truth",fdp=observed["fdp"],rmse=observed["proportion_rmse"],common_axis_error_norm=0.0))
    return records, genes


def run(kind, pseudobulk, doses, out):
    aligned = kind == "alignment"
    genes, markers = panels()
    m = training_inputs(pseudobulk, genes, markers)
    dose = pd.read_csv(doses, float_precision="round_trip")
    dose = dose.set_index("gene_id", verify_integrity=True).applied_count_multiplier
    if set(dose.index) != set(genes) or not dose.between(.25, 4).all():
        raise ValueError("Invalid empirical dose vector")
    m["fold"] = dose.loc[genes].to_numpy()
    methods = ("count_broad", "count_fixed") if aligned else ("complete", "tmm", "mrn")
    rows = []
    with (gzip.open(out / "genes.csv.gz", "wt", encoding="utf8", newline="") if aligned else nullcontext()) as f:
        gw = csv.writer(f) if aligned else None
        if gw:
            gw.writerow("donor direction draw outcome method gene_id null delta_beta composition noise predicted_from_reference beta0_se q0 q1 crossed".split())
        for donor, direction in product(range(12), DIRECTIONS):
            for rep in range(20 if aligned else 60):
                r, g = unit(m, donor, direction, rep, aligned)
                rows.extend(r)
                if gw:
                    gw.writerows(g)
            print(f"{kind}: donor {donor + 1}/12, {direction}", flush=True)
    aggregate(out, rows, methods)
