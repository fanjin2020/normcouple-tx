"""Load the public GSE193141 donor metadata without using expression results."""
from __future__ import annotations

import csv
import json
from collections import Counter
import sys

from geo import read_meta, dump
from hashlib import file_digest

def digest(path):
    with path.open("rb") as f: return file_digest(f,"sha256").hexdigest()

PINS = {
    "GSE193141_counts.csv.gz":"a1573015c55175b688e77cc686dd0264ef7ec89e5b1a8e1115535ec9945617a4",
    "GSE193141_meta.txt.gz":"b9c7a9f05ed08a7c5867b29151c12da76c808c6854d5044c0960812a28bfb28b",
    "Morandini_Supplement_7.tsv":"9d5959d5a16c0ca4dd0e69c6d795902996b0f81c4784e4f73cdfbd821a7860e1",
    "mRNA_cell_default.rda":"e351a4b00be3bf1633ff305e87656a21f00be6c1583e1e6f7f4b2a064c877cfb",
}
PARENT = {"Monocytes","Lymphocytes","B_Cells","NK_Cells","T_Cells","CD4_T_Cells","CD8_T_Cells"}


def prepare(src, out):
    assert sys.version_info[:3] == (3,12,14)
    for name, sha in PINS.items():
        assert digest(src/name) == sha, name
    info = read_meta(src/"GSE193141_meta.txt.gz")
    geo = {r["gsm"]:r for r in info}
    assert len(geo) == len(info) == 159
    supp = []
    with (src/"Morandini_Supplement_7.tsv").open(newline="",encoding="utf-8-sig") as f:
        r = csv.reader(f,delimiter="\t")
        head = next(r)
        for j,row in enumerate(r,1):
            # The published R table includes a leading unlabeled row number.
            assert row[0] == str(j)
            supp.append(dict(zip(head,row[1:],strict=True)))
    assert set(geo) == {r["GSM_rna"] for r in supp} and len(supp) == 159
    assert len({r["Subject"] for r in supp}) == 159
    record, excluded = [], []
    for r in supp:
        gsm = r["GSM_rna"]
        g = geo[gsm]
        age, sex = int(r["Age"]),r["Sex"]
        assert (int(g["age"]),g["gender"],g["title"]) == (age,sex,"RNA_"+r["Subject"])
        assert r["PassesQC_rna"] in ("TRUE","FALSE") and sex in ("M","F")
        reason = None
        if r["PassesQC_rna"] != "TRUE":
            reason = "source_RNA_QC"
        elif any(r[k] in ("","NA","NaN") for k in PARENT):
            reason = "incomplete_flow"
        if reason:
            excluded.append({"gsm":gsm,"reason":reason})
            continue
        f = {k:float(r[k]) for k in PARENT}
        assert all(0 < v < 100 for v in f.values())
        lymph = f["Lymphocytes"]/(f["B_Cells"]+f["T_Cells"]+f["NK_Cells"])
        t = f["T_Cells"]/(f["CD4_T_Cells"]+f["CD8_T_Cells"])
        bulk = [f["B_Cells"]*lymph, f["CD4_T_Cells"]*lymph*t, f["CD8_T_Cells"]*lymph*t,
                f["NK_Cells"]*lymph, f["Monocytes"]]
        assert abs(sum(bulk)-f["Lymphocytes"]-f["Monocytes"])<1e-10
        record.append(dict(gsm=gsm, count_column=g["title"], age=age,
                           sex_male=int(sex=="M"), submission_block=int(gsm.startswith("GSM610")),
                           **dict(zip(("B-cells","CD4","CD8","NK","Monocytes"),
                                      [v/sum(bulk) for v in bulk],strict=True))))
    tally = Counter(r["reason"] for r in excluded)
    assert tally == {"source_RNA_QC":15,"incomplete_flow":3}
    assert len(record) == 141
    out.mkdir(exist_ok=True,parents=True)
    dump(out/"samples.csv",record)
    dump(out/"exclusions.csv",excluded)
    receipt = dict(status="pass", source_samples=159, RNA_QC_and_flow=len(record),
                   source_exclusions=dict(tally), fully_matched_source_age_sex=159, inputs=PINS)
    (out/"input_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
    print(receipt,flush=True)
