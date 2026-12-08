"""Summarize effect trade-offs from the fitting and donor resampling stages."""
import csv,sys
from pathlib import Path
from tables import read

def run(results,out):
    rows=[]
    def add(row,design,estimand,setting,unit,lo,hi):
        rows.append([design,estimand,setting,unit,*[100*float(row[c]) for c in ("mean",lo,hi)]])
    for r in read(results/"core/grid_contrasts.csv"):
        if [r[k] for k in ("reference_source","target_source","grid_id","outcome","method","metric","reference")]==["SEAAD","SEAAD","zero","up025","marker_matched","power","tmm"]:
            add(r,"internal_no_probe","MRN_minus_TMM_power","effect_0.25","percentage_points","low","high")
    for r in read(results/"mixtures/exclusion/paired.csv"):
        if (r["probe"],r["method"],r["minus"],r["metric"],r["outcome"])==("measured_test","complete","tmm","power","sparse"):
            add(r,"heldout_post_probe","complete_minus_TMM_power",r["direction"],"percentage_points","donor_low","donor_high")
    for r in read(results/"mixtures/exclusion/summary.csv"):
        if (r["probe"],r["method"],r["metric"],r["outcome"])==("measured_test","complete","fdp","null"):
            add(r,"heldout_post_probe","complete_global_null_FDR",r["direction"],"percent","donor_low","donor_high")
    if len(rows)!=5:raise ValueError("Incomplete benchmark for paired power/FDR comparison")
    with (out/"tradeoffs.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow("design estimand setting unit estimate low high".split());w.writerows(rows)
if __name__=="__main__":run(*map(Path,sys.argv[1:]))
