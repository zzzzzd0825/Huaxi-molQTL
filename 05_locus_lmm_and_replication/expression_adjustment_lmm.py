"""Paired GRM-REML effect-size comparison before and after adjustment for total gene expression."""
from pathlib import Path
import os

os.environ.update(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2")
import numpy as np, pandas as pd, json

O = Path(__file__).resolve().parent
P = O.parent
D = O / "effect_sizes"
D.mkdir(exist_ok=True)
frames = []
for t in ["liver", "muscle"]:
    z = pd.read_csv(
        P / f"locus_lmm/signals/{t}_kinship_sensitivity.tsv", sep="\t"
    )
    z["tissue"] = t
    frames.append(z)
z = pd.concat(frames, ignore_index=True)
keys = ["tissue", "gene_id", "phenotype_id", "variant_id", "qtl"]
assert len(z) == 24394 and not z.duplicated(keys + ["model"]).any()
u = z[z.model.eq("genetic_conditioning_GRM")].drop(columns="model")
v = z[z.model.eq("expression_genetic_conditioning_GRM")].drop(columns="model")
a = u.merge(v, on=keys, suffixes=("_before", "_after"), validate="one_to_one")
assert len(a) == 12197
a["estimated_pair"] = a.status_before.eq("estimated") & a.status_after.eq("estimated")
good = a.estimated_pair
assert np.allclose(a.loc[good, "n_before"], a.loc[good, "n_after"], rtol=0, atol=0)
assert (
    np.isfinite(a.loc[good, ["beta_before", "beta_after", "se_before", "se_after"]])
    .all()
    .all()
)
for m in ["before", "after"]:
    a["CI95_lower_" + m] = a["beta_" + m] - 1.95996398454 * a["se_" + m]
    a["CI95_upper_" + m] = a["beta_" + m] + 1.95996398454 * a["se_" + m]
a["beta_delta"] = a.beta_after - a.beta_before
a["absolute_beta_delta"] = a.beta_after.abs() - a.beta_before.abs()
a["direction_concordant"] = np.sign(a.beta_before).eq(np.sign(a.beta_after))
a["absolute_beta_decreased"] = a.beta_after.abs().lt(a.beta_before.abs())
a["baseline_z"] = a.beta_before / a.se_before
a["ratio_eligible"] = good & a.baseline_z.abs().ge(2)
a["absolute_beta_ratio"] = np.where(
    a.ratio_eligible, a.beta_after.abs() / a.beta_before.abs(), np.nan
)
a.to_csv(D / "paired_effect_sizes.tsv.gz", sep="\t", index=False)
summary = []
rng = np.random.default_rng(20261012)
for (t, q), s in a[good].groupby(["tissue", "qtl"]):
    metrics = {
        "median_absolute_beta_delta": s.absolute_beta_delta.to_numpy(),
        "direction_concordance": s.direction_concordant.astype(float).to_numpy(),
        "absolute_beta_decreased_fraction": s.absolute_beta_decreased.astype(
            float
        ).to_numpy(),
    }
    groups = [np.flatnonzero(s.gene_id.to_numpy() == g) for g in s.gene_id.unique()]
    B = {k: [] for k in metrics}
    for _ in range(2000):
        ix = np.concatenate(
            [groups[i] for i in rng.integers(0, len(groups), len(groups))]
        )
        for k, x in metrics.items():
            B[k].append(
                float(np.median(x[ix]) if k.startswith("median") else np.mean(x[ix]))
            )
    for k, x in metrics.items():
        summary.append(
            dict(
                tissue=t,
                qtl=q,
                statistic=k,
                value=float(np.median(x) if k.startswith("median") else np.mean(x)),
                CI95_lower=float(np.quantile(B[k], 0.025)),
                CI95_upper=float(np.quantile(B[k], 0.975)),
                pairs=len(s),
                genes=s.gene_id.nunique(),
                bootstrap_unit="gene",
                bootstrap_replicates=2000,
            )
        )
    sratio = s.loc[s.ratio_eligible, "absolute_beta_ratio"]
    summary.append(
        dict(
            tissue=t,
            qtl=q,
            statistic="median_absolute_beta_ratio_baseline_abs_z_ge_2",
            value=float(sratio.median()),
            pairs=len(sratio),
            genes=s.loc[s.ratio_eligible, "gene_id"].nunique(),
        )
    )
pd.DataFrame(summary).to_csv(D / "effect_size_summary.tsv", sep="\t", index=False)
qa = {
    "complete": True,
    "models_refitted": False,
    "model_rows": len(z),
    "paired_records": len(a),
    "estimated_pairs": int(good.sum()),
    "estimated_by_tissue": a[good].groupby("tissue").size().to_dict(),
    "excluded_status_counts": a[~good]
    .groupby(["tissue", "status_after"])
    .size()
    .to_dict()
    .__str__(),
    "same_n_in_every_estimated_pair": True,
    "selection": "Previously selected non-eQTL joint leads with max eQTL lead r2 <0.8 or no eQTL lead; postselection descriptive analysis",
    "paired_delta_significance_tested": False,
    "bootstrap": "2000 gene-cluster resamples; summary intervals only",
}
(D / "COMPLETE.json").write_text(json.dumps(qa, indent=2))
print(json.dumps(qa), flush=True)
