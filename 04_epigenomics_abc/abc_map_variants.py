"""Map fine-mapped cis-molQTLs (PIP >= 0.50) to Activity-by-Contact enhancer-gene predictions."""
import os
import sys
from pathlib import Path

import pandas as pd

W = Path(os.environ.get("HUAXI_PROJECT_ROOT", "/path/to/huaxi-molqtl")) / "outputs" / "epigenomics/abc"
RES = W / "ABC" / (sys.argv[1] if len(sys.argv) > 1 else "results_cattle")
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else W / "variant_mapping"
OUT.mkdir(exist_ok=True)

SNPS = [
    (113022031, "rs211502927"), (113022488, "rs383837147"), (113023566, "rs211034326"),
    (113024157, "rs109993994"), (113037479, "rs381931283"), (113043067, "rs41257417"),
    (113049104, "rs210886649"), (113050032, "rs109488093"),
]
FOCUS = ["NAGA", "PHETA2", "SMDT1", "NDUFA6"]
THRESH = float(os.environ.get("ABC_THRESH", "0.016"))

pd.set_option("display.width", 250, "display.max_columns", 30)
for bs in os.environ.get("ABC_BIOSAMPLES", "HX_Muscle,HX_Liver").split(","):
    pdir = RES / bs / "Predictions"
    allp = pd.read_csv(pdir / "EnhancerPredictionsAllPutative.tsv.gz", sep="\t")
    allp = allp[allp["chr"].astype(str) == "chr5"]
    loc = allp[(allp.end > 112500000) & (allp.start < 113600000)].copy()
    loc.to_csv(OUT / f"{bs}_locus_pairs.tsv", sep="\t", index=False)

    rows = []
    for bp, rs in SNPS:
        hit = loc[(loc.start < bp) & (loc.end >= bp)]
        if hit.empty:
            rows.append({"biosample": bs, "rsid": rs, "bp": bp, "element": "none", "class": "", "TargetGene": "",
                         "distance": None, "activity_base": None, "ABC.Score": None, "rank_in_element": None,
                         "pass_threshold": False})
            continue
        elem = hit.iloc[0]["name"]
        e = hit[hit["name"] == elem].sort_values("ABC.Score", ascending=False).reset_index(drop=True)
        for i, r in e.iterrows():
            if r["ABC.Score"] <= 0 and r["TargetGene"] not in FOCUS:
                continue
            rows.append({"biosample": bs, "rsid": rs, "bp": bp, "element": elem, "class": r["class"],
                         "TargetGene": r["TargetGene"], "distance": int(r["distance"]),
                         "activity_base": round(r["activity_base"], 3), "ABC.Score": round(r["ABC.Score"], 4),
                         "rank_in_element": i + 1, "pass_threshold": bool(r["ABC.Score"] >= THRESH)})
    v = pd.DataFrame(rows)
    v.to_csv(OUT / f"{bs}_variants_ABC.tsv", sep="\t", index=False)
    print(f"\n===== {bs}: variants -> ABC element -> gene (genes with ABC>0 or focus genes) =====")
    print(v[(v.TargetGene.isin(FOCUS)) | (v.rank_in_element.fillna(99) <= 3) | (v.element == "none")].to_string(index=False))

    print(f"\n===== {bs}: elements predicted to regulate focus genes (ABC >= {THRESH}) =====")
    g = loc[(loc.TargetGene.isin(FOCUS)) & (loc["ABC.Score"] >= THRESH)].sort_values(["TargetGene", "ABC.Score"], ascending=[True, False])
    print(g[["TargetGene", "name", "start", "end", "class", "distance", "activity_base", "ABC.Score"]].to_string(index=False))
    snp_elems = set(v.element) - {"none"}
    summ = loc[loc.TargetGene.isin(FOCUS)].groupby("TargetGene").apply(
        lambda d: pd.Series({
            "n_elements_pass": int((d["ABC.Score"] >= THRESH).sum()),
            "sum_ABC_all": round(d["ABC.Score"].sum(), 3),
            "sum_ABC_from_variant_elements": round(d[d["name"].isin(snp_elems)]["ABC.Score"].sum(), 4),
        }))
    print(f"\n===== {bs}: focus-gene summary =====")
    print(summ.to_string())
    summ.to_csv(OUT / f"{bs}_focus_gene_summary.tsv", sep="\t")
