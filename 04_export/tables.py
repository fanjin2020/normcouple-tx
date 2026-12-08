"""Export stage outputs into indexed, reviewer-readable tables."""
import csv,gzip,shutil
def read(p):
    with (gzip.open(p,"rt",newline="",encoding="utf-8-sig") if p.suffix==".gz" else p.open(newline="",encoding="utf-8-sig")) as f:return list(csv.DictReader(f))


def export_peer_comparison(results, destination):
    """Compare updating the focal p value alone with updating focal and peer p values."""
    pairs = [f"cortex/{ref}/{fit}" for ref in ("LIBD", "SEAAD") for fit in ("hc3", "voom")]
    pairs += ["blood/all59", "blood/shared_flowcell47"]
    rows = []
    for pair in pairs:
        source = results / pair / "peer_summary.csv"
        records = read(source)
        if len(records) != 2 or {r["direction"] for r in records} != {"gain", "loss"}:
            raise ValueError(f"{source}: expected one gain and one loss summary")
        for r in records:
            total, need_peers = int(r["changes"]), int(r["positive"])
            if not 0 <= need_peers <= total:
                raise ValueError(f"{source}: invalid crossing counts")
            rows.append((pair, r["direction"], total, total - need_peers, need_peers))
    pooled = tuple(sum(r[j] for r in rows) for j in (2, 3, 4))
    with destination.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(("fitted_pair", "direction", "endpoint_crossings", "focal_p_sufficient", "peer_updates_required"))
        writer.writerows(rows)
        writer.writerow(("pooled", "all", *pooled))


def export(track,result,out):
    patterns={"blood":["*/endpoint_summary.csv","*/cube_counts.csv","*/peer_witnesses.csv","path/path_summary.csv","orientation/direction_paired_contrasts.csv","angle/angle_summary.csv"],
      "flow":["preparation_summary.csv","external_composition.csv","external_contrasts.csv","external_intervals.csv","external_genes.csv"],
      "cortex":["*/hc3/endpoint_summary.csv","*/voom/endpoint_summary.csv","*/*/cube_counts.csv","*/*/peer_witnesses.csv","*/paths/grid.csv","LIBD/paths/comparison.csv","LIBD/paths/logratio/*totals.csv","LIBD/paths/logratio/both_paths.csv.gz","LIBD/paths/logratio/independent_R.csv","LIBD/curve.csv"],
      "core":["mechanism.csv","paired_precision.csv","TableS*.csv"],"mixtures":["*/summary.csv","*/paired.csv","scenario_points.csv","scenario_correlations.csv","benchmark_summary.csv","TableS*.csv"],"renal":["renal_discrepancy.csv","renal_signed.csv","renal_gene_summary.csv","renal16_continuous_witness.csv.gz"],
      "public-blood":["*/grids.csv","*/witness.csv","locked_candidates.csv","validation_yield.csv"],
      "physical":["*mixture_predictions.csv","*mixture_summary.csv","mixture_independent_check.csv"]}[track]
    if track=="cortex":patterns+=["*/*/attribution.csv","*/*/four_workflow*.csv","*/*/decisions.csv.gz","clinical_projection.csv","TableS27A.csv","*/*/peer_summary.csv","*/paths/geometry_overlap.csv","LIBD/paths/logratio/gene_classes.csv.gz"]
    if track=="blood":patterns+=["*/attribution.csv","*/peer_summary.csv","*/summary.csv","*/four_workflow*.csv","*/decisions.csv.gz","path/path_local_summary.csv","continuous/*_continuous_witness.csv.gz","count_model/nb_summary.csv","count_model/nb_diagnostics.csv"]
    index=[]
    for pattern in patterns:
        for p in sorted(result.glob(pattern)):
            name="_".join(p.relative_to(result).parts);shutil.copyfile(p,out/name)
            with (gzip.open(p,"rt",newline="",encoding="utf-8-sig") if p.suffix==".gz" else p.open(newline="",encoding="utf-8-sig")) as h:
                reader=csv.reader(h);next(reader);n=sum(1 for _ in reader)
            index.append(dict(filename=name,source=p.relative_to(result).as_posix(),records=n))
    if not index:raise ValueError("No newly computed tables in "+str(result))
    with (out/"index.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=["filename","source","records"]);w.writeheader();w.writerows(index)


if __name__ == "__main__":
    import argparse
    from pathlib import Path
    parser = argparse.ArgumentParser(description="Export the focal-p comparison from six completed endpoint fits.")
    parser.add_argument("results", type=Path, help="WORK/results with the native peer_summary.csv files")
    parser.add_argument("destination", type=Path, help="Destination CSV")
    args = parser.parse_args()
    export_peer_comparison(args.results, args.destination)
