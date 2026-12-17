"""Cached stepwise conditional cis-molQTL permutation discovery built on tensorQTL."""
import os
import sys
import argparse
import inspect
import time
import json
import fcntl
from pathlib import Path
from mapping_validation import capture_context, prepare_output, require_report

os.environ.update(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2")
ap = argparse.ArgumentParser()
ap.add_argument("stage", choices=["validate", "chromosome"])
ap.add_argument("--tissue", default="liver")
ap.add_argument("--chrom", default="29")
ap.add_argument("--gpu", default="0")
ap.add_argument("--probe-residualizer", action="store_true")
a = ap.parse_args()
os.environ["CUDA_VISIBLE_DEVICES"] = a.gpu
import numpy as np
import pandas as pd
import torch
from tensorqtl import cis, genotypeio

torch.set_num_threads(2)
torch.cuda.set_per_process_memory_fraction(0.08)
O = Path(__file__).resolve().parent
P = Path(os.environ["HUAXI_PROJECT_ROOT"])
D, T = prepare_output(os.environ.get("HUAXI_OUTPUT_ROOT", "results"), a.tissue)
qtls = ["eQTL", "exonQTL", "isoQTL", "sQTL", "stQTL", "apaQTL", "edQTL"]
modes = ["full", "expression"] + ["without_" + q for q in qtls]
kw = dict(maf_threshold=0.05, nperm=10000, window=1000000, seed=20260920, verbose=False)
J = P / "joint_mapping" / a.tissue
inputs = {
    name: J / (name + ".pkl")
    for name in ["phenotypes", "positions", "groups", "covariates"]
}
prefix = Path(os.environ["HUAXI_MOLQTL_ROOT"]) / a.tissue / a.tissue
inputs.update({ext: Path(str(prefix) + "." + ext) for ext in ["bed", "bim", "fam"]})
inputs.update(
    cis_source=Path(cis.__file__),
    genotypeio_source=Path(genotypeio.__file__),
    core_source=Path(cis.__file__).with_name("core.py"),
)
parameters = dict(
    tissue=a.tissue,
    modes=modes,
    device=torch.cuda.get_device_name() if torch.cuda.is_available() else "cpu",
    **kw,
)
context = capture_context(inputs, parameters)
require_report(T / "VALIDATION.json", context, validation=True)
require_report(T / "PRIMARY_COMPLETE.json", context)
cache_inputs = dict(inputs, **{m: T / (m + "_cis_BH.tsv") for m in modes})
cache_context = capture_context(cache_inputs, parameters)

class Quiet:
    def write(self, *args, **kwargs):
        pass

locks = []
if a.stage == "chromosome":
    require_report(
        D / ("CACHE_VALIDATED_" + a.tissue + ".json"), cache_context, validation=True
    )
    try:
        for mode in modes:
            dest = T / mode
            dest.mkdir(exist_ok=True)
            f = (dest / f"chr{a.chrom}.lock").open("a")
            fcntl.flock(f.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            locks.append(f)
    except BlockingIOError:
        print("BUSY", a.tissue, a.chrom)
        sys.exit(75)
    for mode in modes:
        marker = T / mode / f"chr{a.chrom}.json"
        table = marker.with_suffix(".tsv")
        if marker.exists() or table.exists():
            require_report(marker, cache_context)
            if not table.is_file():
                raise RuntimeError("Incomplete output; use a new HUAXI_OUTPUT_ROOT")
    if all((T / m / f"chr{a.chrom}.json").exists() for m in modes):
        print("ALREADY_COMPLETE")
        sys.exit()

def include(p, m):
    return (
        m == "full"
        or (m == "expression" and p.split("|")[0] == "eQTL")
        or (m.startswith("without_") and p.split("|")[0] != m[8:])
    )

native_src = inspect.getsource(cis.map_independent)
before, after = native_src.rsplit("else:  # grouped phenotypes", 1)
assert after.count("and variant_id not in variant_set:") == 1
after = after.replace(
    "and variant_id not in variant_set:", "and res_s['variant_id'] not in variant_set:"
).replace("variant_set.add(variant_id)", "variant_set.add(res_s['variant_id'])")
fixed_src = before + "else:  # grouped phenotypes" + after
ns = dict(cis.map_independent.__globals__)
exec(fixed_src, ns)
native = ns["map_independent"]
ph = pd.read_pickle(J / "phenotypes.pkl")
pos = pd.read_pickle(J / "positions.pkl")
gr = pd.read_pickle(J / "groups.pkl")
cov = pd.read_pickle(J / "covariates.pkl")
ix = gr.index[pos.chr.astype(str).eq(a.chrom)]
ph = ph.loc[ix]
pos = pos.loc[ix]
gr = gr.loc[ix]
assert (pos.groupby(gr).nunique() == 1).all().all()
reader = genotypeio.PlinkReader(
    (os.environ["HUAXI_MOLQTL_ROOT"] + "/") + a.tissue + "/" + a.tissue,
    select_samples=ph.columns.tolist(),
)
arr, v = reader.get_region(a.chrom, sample_ids=ph.columns.tolist())
gd = pd.DataFrame(arr, index=v.index, columns=ph.columns)
vd = pd.DataFrame(dict(chrom=a.chrom, pos=v.values), index=v.index)
cfs = {m: pd.read_csv(T / (m + "_cis_BH.tsv"), sep="\t", index_col=0) for m in modes}
sig = {m: set(cfs[m].loc[cfs[m].qval <= 0.05, "group_id"]) for m in modes}
carriers = {
    m: cfs[m].loc[cfs[m].qval <= 0.05].sort_values("pval_beta").iloc[[-1]]
    for m in modes
}
genes = sorted(set(gr) & set.union(*sig.values()))
if a.stage == "validate":
    require_report(T / "full" / f"chr{a.chrom}.json", cache_context)
    z = pd.read_csv(T / "full" / f"chr{a.chrom}.tsv", sep="\t")
    ordered = z.groupby("group_id").size().sort_values(ascending=False).index.tolist()
    delta = sorted((sig["full"] ^ sig["expression"]) & set(gr))
    genes = list(dict.fromkeys(ordered[:2] + delta[:2] + genes[:2]))[:6]
print("GENES", len(genes), flush=True)
np.random.seed(20260920)
sample_ix = np.arange(ph.shape[1])
perm = torch.LongTensor(
    np.array([np.random.permutation(sample_ix) for _ in range(10000)])
).cuda()
cache = {}
residualizer_keys = {}
stats = dict(hits=0, computed=0, distinct_residualizers=0)

def memo(phenotype_id, condition_key, *args, **kwargs):
    residualizer = kwargs["residualizer"]
    if not hasattr(residualizer, "_cache_identity"):
        q = residualizer.Q_t.detach().cpu()
        known = residualizer_keys.setdefault(condition_key, [])
        ident = next((i for i, old in enumerate(known) if torch.equal(q, old)), None)
        if ident is None:
            ident = len(known)
            known.append(q)
            stats["distinct_residualizers"] += 1
        residualizer._cache_identity = ident
    key = (str(phenotype_id), condition_key, residualizer._cache_identity)
    if key not in cache:
        cache[key] = tuple(
            x.detach().cpu() for x in cis.calculate_cis_permutations(*args, **kwargs)
        )
        stats["computed"] += 1
    else:
        stats["hits"] += 1
    return [x.clone() for x in cache[key]]

memo_after = after
needle = "res = calculate_cis_permutations(genotypes_t, phenotype_t, permutation_ix_t,"
assert memo_after.count(needle) == 2
memo_after = memo_after.replace(
    needle,
    "res = _memo(phenotype_id, condition_key, genotypes_t, phenotype_t, permutation_ix_t,",
)
forward = "                residualizer = Residualizer(torch.tensor(covariates, dtype=torch.float32).to(device))\n\n                # iterate over phenotypes"
backward = "                    residualizer = Residualizer(torch.tensor(covariates, dtype=torch.float32).to(device))\n\n                    # iterate over phenotypes"
assert memo_after.count(forward) == 1 and memo_after.count(backward) == 1
memo_after = memo_after.replace(
    forward,
    forward.replace(
        "\n\n", "\n                condition_key = tuple(dosage_dict)\n\n", 1
    ),
)
memo_after = memo_after.replace(
    backward,
    backward.replace(
        "\n\n",
        "\n                    condition_key = tuple(np.setdiff1d(forward_df['variant_id'], variant_id))\n\n",
        1,
    ),
)
memo_src = before + "else:  # grouped phenotypes" + memo_after
b = memo_src.index("    # permutation indices")
e = memo_src.index("    res_df = []", b)
memo_src = memo_src[:b] + "    permutation_ix_t = _permutation_ix_t\n\n" + memo_src[e:]
scope = dict(cis.map_independent.__globals__)
scope.update(_memo=memo, _permutation_ix_t=perm)
exec(memo_src, scope)
run = scope["map_independent"]
out = {m: [] for m in modes}
start = time.time()
for ii, gene in enumerate(genes):
    ids = gr.index[gr.eq(gene)]
    anchor = int(pos.loc[ids[0], "pos"])
    lo = int(vd.pos.searchsorted(anchor - 1000000, side="left"))
    hi = int(vd.pos.searchsorted(anchor + 1000000, side="right"))
    gg = gd.iloc[lo:hi]
    vv = vd.iloc[lo:hi]
    cache.clear()
    residualizer_keys.clear()
    for mode in modes:
        if gene not in sig[mode]:
            continue
        ids_mode = pd.Index([p for p in ids if include(p, mode)])
        cf = pd.concat(
            [cfs[mode][cfs[mode].group_id.eq(gene)], carriers[mode]]
        ).drop_duplicates("group_id")
        zz = run(
            gg,
            vv,
            cf,
            ph.loc[ids_mode],
            pos.loc[ids_mode],
            covariates_df=cov,
            group_s=gr.loc[ids_mode],
            logger=Quiet(),
            **kw,
        )
        assert not zz.duplicated(["group_id", "variant_id"]).any()
        out[mode].append(zz)
    if ii % 50 == 0:
        print(
            "PROGRESS",
            ii,
            len(genes),
            "seconds",
            round(time.time() - start),
            stats,
            flush=True,
        )
out = {
    m: (
        pd.concat(z, ignore_index=True)
        if z
        else pd.DataFrame(columns=["phenotype_id", "group_id", "variant_id", "rank"])
    )
    for m, z in out.items()
}
if a.stage == "validate":
    comparisons = []
    failures = []
    for mode in modes:
        ids = gr.index[
            gr.isin(genes)
            & pd.Series([include(p, mode) for p in gr.index], index=gr.index)
        ]
        if not len(set(gr.loc[ids]) & sig[mode]):
            continue
        ref = native(
            gd,
            vd,
            cfs[mode],
            ph.loc[ids],
            pos.loc[ids],
            covariates_df=cov,
            group_s=gr.loc[ids],
            logger=Quiet(),
            **kw,
        )
        keys = ["group_id", "rank", "variant_id", "phenotype_id"]
        rr = ref.sort_values(keys).reset_index(drop=True)
        zz = out[mode].sort_values(keys).reset_index(drop=True)
        rr.to_csv(
            D / ("cache_validation_native_" + mode + ".tsv"), sep="\t", index=False
        )
        zz.to_csv(
            D / ("cache_validation_cached_" + mode + ".tsv"), sep="\t", index=False
        )
        assert rr[keys].equals(zz[keys]), (mode, rr[keys].to_dict(), zz[keys].to_dict())
        for col in [
            "pval_beta",
            "pval_perm",
            "pval_nominal",
            "slope",
            "slope_se",
            "beta_shape1",
            "beta_shape2",
        ]:
            if not np.allclose(rr[col], zz[col], rtol=1e-6, atol=1e-10, equal_nan=True):
                diff = rr[keys].copy()
                diff["native"] = rr[col]
                diff["cached"] = zz[col]
                diff["absolute_difference"] = np.abs(rr[col] - zz[col])
                diff["relative_difference"] = diff.absolute_difference / np.maximum(
                    np.abs(rr[col]), 1e-300
                )
                print(
                    "NUMERICAL_DIFFERENCE",
                    mode,
                    col,
                    diff.sort_values("absolute_difference", ascending=False)
                    .head(8)
                    .to_string(index=False),
                    flush=True,
                )
                failures.append((mode, col))
            comparisons.append(
                dict(
                    mode=mode,
                    column=col,
                    maximum_absolute_difference=float(
                        np.nanmax(np.abs(rr[col] - zz[col]))
                    ),
                )
            )
    if failures:
        mode = "full"
        ids = gr.index[gr.isin(genes)]
        repeat = native(
            gd,
            vd,
            cfs[mode],
            ph.loc[ids],
            pos.loc[ids],
            covariates_df=cov,
            group_s=gr.loc[ids],
            logger=Quiet(),
            **kw,
        )
        repeat.to_csv(
            D / "cache_validation_native_repeat_full.tsv", sep="\t", index=False
        )
        raise AssertionError(failures)
    qa = dict(
        validation_context=cache_context,
        native_equivalence_verified=True,
        tissue=a.tissue,
        chromosome=a.chrom,
        genes=genes,
        comparisons=comparisons,
        cache_statistics=stats,
        seconds=time.time() - start,
    )
    if capture_context(cache_inputs, parameters) != cache_context:
        raise RuntimeError("Mapping inputs or environment changed during this run")
    (D / ("CACHE_VALIDATED_" + a.tissue + ".json")).write_text(json.dumps(qa, indent=2))
    (D / "cached_native_map_independent.py").write_text(memo_src)
    if all(
        (D / ("CACHE_VALIDATED_" + t + ".json")).exists() for t in ["liver", "muscle"]
    ):
        checks = [
            json.loads((D / ("CACHE_VALIDATED_" + t + ".json")).read_text())
            for t in ["liver", "muscle"]
        ]
        (D / "CACHE_VALIDATED.json").write_text(
            json.dumps(
                dict(
                    native_equivalence_verified=all(
                        x["native_equivalence_verified"] for x in checks
                    ),
                    tissue_validations=checks,
                ),
                indent=2,
            )
        )
    print("CACHE_EQUIVALENCE_PASS", json.dumps(qa), flush=True)
else:
    for mode, z in out.items():
        path = T / mode / f"chr{a.chrom}.tsv"
        if path.with_suffix(".json").exists():
            require_report(path.with_suffix(".json"), cache_context)
            old = pd.read_csv(path, sep="\t")
            keys = ["group_id", "variant_id", "phenotype_id", "rank"]
            try:
                pd.testing.assert_frame_equal(
                    old[keys].sort_values(keys).reset_index(drop=True),
                    z[keys].sort_values(keys).reset_index(drop=True),
                    check_dtype=False,
                    check_exact=True,
                )
            except AssertionError:
                diag = D / "identity_discrepancies"
                diag.mkdir(exist_ok=True)
                for mm, zz in out.items():
                    zz.to_csv(
                        diag / f"{a.tissue}_chr{a.chrom}_{mm}_cached.tsv",
                        sep="\t",
                        index=False,
                    )
                raise
            continue
        assert not z.duplicated(["group_id", "variant_id"]).any()
        assert not z.duplicated(["group_id", "rank"]).any()
        z.to_csv(path, sep="\t", index=False)
        path.with_suffix(".json").write_text(
            json.dumps(
                dict(
                    validation_context=cache_context,
                    tissue=a.tissue,
                    mode=mode,
                    chrom=a.chrom,
                    signals=len(z),
                    genes=z.group_id.nunique(),
                    seconds=time.time() - start,
                    native_decisions_with_validated_permutation_cache=True,
                )
            )
        )
    (T / f"cache_chr{a.chrom}.json").write_text(
        json.dumps(
            dict(complete=True, seconds=time.time() - start, cache_statistics=stats)
        )
    )
    print(
        "CHROMOSOME_COMPLETE",
        a.tissue,
        a.chrom,
        "seconds",
        round(time.time() - start),
        stats,
        flush=True,
    )
