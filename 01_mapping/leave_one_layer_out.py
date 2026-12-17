"""Leave-one-modality-out and combined tensorQTL grouped permutation mapping."""
import os
import sys
import time
import json
import inspect
import argparse
from pathlib import Path
from mapping_validation import capture_context, prepare_output, require_report

os.environ.update(OMP_NUM_THREADS="2", OPENBLAS_NUM_THREADS="2", MKL_NUM_THREADS="2")
ap = argparse.ArgumentParser()
ap.add_argument(
    "stage", choices=["validate", "primary", "merge", "conditional", "finalize"]
)
ap.add_argument("--tissue", default="liver")
ap.add_argument("--chrom", default="29")
ap.add_argument("--gpu", default="0")
ap.add_argument("--mode", default="full")
a = ap.parse_args()
os.environ["CUDA_VISIBLE_DEVICES"] = a.gpu
import numpy as np
import pandas as pd
import torch
from scipy.stats import false_discovery_control
from tensorqtl import cis, genotypeio

torch.set_num_threads(2)
if torch.cuda.is_available():
    torch.cuda.set_per_process_memory_fraction(0.08)
O = Path(__file__).resolve().parent
P = Path(os.environ["HUAXI_PROJECT_ROOT"])
D, T = prepare_output(os.environ.get("HUAXI_OUTPUT_ROOT", "results"), a.tissue)
QTLS = ["eQTL", "exonQTL", "isoQTL", "sQTL", "stQTL", "apaQTL", "edQTL"]
MODES = ["full", "expression"] + ["without_" + q for q in QTLS]
J = P / "joint_mapping" / a.tissue

def include(feature, mode):
    q = feature.split("|")[0]
    return (
        mode == "full"
        or (mode == "expression" and q == "eQTL")
        or (mode.startswith("without_") and q != mode[8:])
    )

def transformed():
    s = inspect.getsource(cis.map_cis)
    old = """            res_s = _process_group_permutations(buf, variant_df, igc.phenotype_start[phenotype_ids[0]],
                                                igc.phenotype_end[phenotype_ids[0]], idof,
                                                group_id, nperm=nperm, beta_approx=beta_approx, logp=logp)
            res_df.append(res_s)"""
    new = """            for mode in MODES:
                selected = [b for b in buf if include(b[-1], mode)]
                if not selected:
                    continue
                res_s = _process_group_permutations(selected, variant_df, igc.phenotype_start[phenotype_ids[0]],
                                                    igc.phenotype_end[phenotype_ids[0]], idof,
                                                    group_id, nperm=nperm, beta_approx=beta_approx, logp=logp)
                res_s['configuration'] = mode
                res_df.append(res_s)"""
    assert s.count(old) == 1
    s = s.replace(old, new)
    ns = dict(cis.map_cis.__globals__)
    ns.update(MODES=MODES, include=include)
    exec(s, ns)
    return ns["map_cis"], s

def corrected_independent():
    s = inspect.getsource(cis.map_independent)
    before, after = s.rsplit("else:  # grouped phenotypes", 1)
    assert (
        after.count("and variant_id not in variant_set:") == 1
        and after.count("variant_set.add(variant_id)") == 1
    )
    after = after.replace(
        "and variant_id not in variant_set:",
        "and res_s['variant_id'] not in variant_set:",
    ).replace("variant_set.add(variant_id)", "variant_set.add(res_s['variant_id'])")
    ns = dict(cis.map_independent.__globals__)
    exec(before + "else:  # grouped phenotypes" + after, ns)
    return ns["map_independent"]

def load():
    ph = pd.read_pickle(J / "phenotypes.pkl")
    pos = pd.read_pickle(J / "positions.pkl")
    gr = pd.read_pickle(J / "groups.pkl")
    cov = pd.read_pickle(J / "covariates.pkl")
    family = gr[gr.index.str.startswith("eQTL|")].drop_duplicates()
    ix = gr.index[gr.isin(set(family)) & pos.chr.astype(str).eq(a.chrom)]
    return ph.loc[ix], pos.loc[ix], gr.loc[ix], cov, family

def genotypes(ph):
    reader = genotypeio.PlinkReader(
        (os.environ["HUAXI_MOLQTL_ROOT"] + "/") + a.tissue + "/" + a.tissue,
        select_samples=ph.columns.tolist(),
    )
    arr, v = reader.get_region(a.chrom, sample_ids=ph.columns.tolist())
    return pd.DataFrame(arr, index=v.index, columns=ph.columns), pd.DataFrame(
        {"chrom": a.chrom, "pos": v.values}, index=v.index
    )

kwargs = dict(
    maf_threshold=0.05, nperm=10000, window=1000000, seed=20260920, verbose=False
)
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
    modes=MODES,
    device=torch.cuda.get_device_name() if torch.cuda.is_available() else "cpu",
    **kwargs
)
context = capture_context(inputs, parameters)
if a.stage != "validate":
    require_report(T / "VALIDATION.json", context, validation=True)
if a.stage in ["conditional", "finalize"]:
    require_report(T / "PRIMARY_COMPLETE.json", context)
    conditional_inputs = dict(inputs, **{m: T / (m + "_cis_BH.tsv") for m in MODES})
    conditional_context = capture_context(conditional_inputs, parameters)
start = time.time()
if a.stage in ["validate", "primary"]:
    dest = T / (
        ("VALIDATION" if a.stage == "validate" else "primary_chr" + a.chrom) + ".pkl"
    )
    if dest.exists() or dest.with_suffix(".json").exists():
        if not dest.exists():
            raise RuntimeError("Incomplete output; use a new HUAXI_OUTPUT_ROOT")
        require_report(
            dest.with_suffix(".json"), context, validation=a.stage == "validate"
        )
        print("Already complete", dest)
        sys.exit()
    ph, pos, gr, cov, family = load()
    if a.stage == "validate":
        genes = gr.drop_duplicates().iloc[:4]
        ix = gr.index[gr.isin(genes)]
        ph = ph.loc[ix]
        pos = pos.loc[ix]
        gr = gr.loc[ix]
    gd, vd = genotypes(ph)
    f, s = transformed()
    z = f(gd, vd, ph, pos, covariates_df=cov, group_s=gr, **kwargs)
    assert not z.duplicated(["configuration", "group_id"]).any()
    assert z.pval_beta.between(0, 1).all()
    qa = dict(
        validation_context=context,
        tissue=a.tissue,
        chrom=a.chrom,
        genes=gr.nunique(),
        features=len(ph),
        rows=len(z),
        seconds=time.time() - start,
    )
    if a.stage == "validate":
        differences = []
        for mode in MODES:
            ix = ph.index[[include(i, mode) for i in ph.index]]
            if not len(ix):
                continue
            v = cis.map_cis(
                gd,
                vd,
                ph.loc[ix],
                pos.loc[ix],
                covariates_df=cov,
                group_s=gr.loc[ix],
                **kwargs
            ).set_index("group_id")
            u = z[z.configuration.eq(mode)].set_index("group_id").loc[v.index]
            assert (v.variant_id == u.variant_id).all()
            for col in [
                "pval_beta",
                "pval_perm",
                "pval_nominal",
                "slope",
                "slope_se",
                "beta_shape1",
                "beta_shape2",
                "group_size",
            ]:
                delta = float(np.max(np.abs(v[col].values - u[col].values)))
                assert np.allclose(v[col], u[col], rtol=1e-6, atol=1e-10), (
                    mode,
                    col,
                    delta,
                )
                differences.append(
                    dict(mode=mode, column=col, max_abs_difference=delta)
                )
        qa["native_comparisons"] = differences
        qa["native_equivalence_verified"] = True
        (D / "shared_native_map_cis.py").write_text(s)
        (D / "tensorqtl_native_map_cis.py").write_text(inspect.getsource(cis.map_cis))
    if capture_context(inputs, parameters) != context:
        raise RuntimeError("Mapping inputs or environment changed during this run")
    z.to_pickle(dest)
    dest.with_suffix(".json").write_text(json.dumps(qa, indent=2))
    print(json.dumps(qa), flush=True)
elif a.stage == "merge":
    for ch in range(1, 30):
        require_report(T / ("primary_chr" + str(ch) + ".json"), context)
    z = pd.concat(
        [pd.read_pickle(T / ("primary_chr" + str(ch) + ".pkl")) for ch in range(1, 30)]
    )
    gr = pd.read_pickle(J / "groups.pkl")
    family = gr[gr.index.str.startswith("eQTL|")].drop_duplicates().tolist()
    report = []
    for mode in MODES:
        zz = z[z.configuration.eq(mode)].copy()
        assert not zz.group_id.duplicated().any()
        pvals = zz.set_index("group_id").pval_beta.reindex(family).fillna(1.0)
        q = pd.Series(false_discovery_control(pvals.values), index=pvals.index)
        zz["qval"] = zz.group_id.map(q)
        zz.to_csv(T / (mode + "_cis_BH.tsv"), sep="\t")
        available = set(zz.group_id)
        pd.DataFrame(
            {
                "gene_id": family,
                "measurable": [x in available for x in family],
                "pval_beta": pvals.values,
                "qval": q.values,
            }
        ).to_csv(T / (mode + "_fixed_family.tsv"), sep="\t", index=False)
        report.append(
            dict(
                configuration=mode,
                tested_family=len(family),
                measurable_groups=len(zz),
                significant_groups=int((zz.qval <= 0.05).sum()),
                beta_threshold=float(zz.loc[zz.qval <= 0.05, "pval_beta"].max()),
            )
        )
    pd.DataFrame(report).to_csv(T / "primary_summary.tsv", sep="\t", index=False)
    (T / "PRIMARY_COMPLETE.json").write_text(
        json.dumps(
            dict(tissue=a.tissue, configurations=report, validation_context=context),
            indent=2,
        )
    )
    print(pd.DataFrame(report).to_string(index=False), flush=True)
elif a.stage == "conditional":
    dest = T / a.mode
    dest.mkdir(exist_ok=True)
    file = dest / ("chr" + a.chrom + ".tsv")
    import fcntl

    lock = (dest / ("chr" + a.chrom + ".lock")).open("a")
    fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
    if file.exists() or file.with_suffix(".json").exists():
        if not file.exists():
            raise RuntimeError("Incomplete output; use a new HUAXI_OUTPUT_ROOT")
        require_report(file.with_suffix(".json"), conditional_context)
        print("Already complete", file)
        sys.exit()
    ph, pos, gr, cov, _ = load()
    ix = ph.index[[include(i, a.mode) for i in ph.index]]
    ph = ph.loc[ix]
    pos = pos.loc[ix]
    gr = gr.loc[ix]
    cf = pd.read_csv(T / (a.mode + "_cis_BH.tsv"), sep="\t", index_col=0)
    sig = set(cf.loc[cf.qval <= 0.05, "group_id"])
    keep = gr.index[gr.isin(sig)]
    if not len(keep):
        z = pd.DataFrame(columns=["phenotype_id", "group_id", "variant_id", "rank"])
    else:
        gd, vd = genotypes(ph)
        z = corrected_independent()(
            gd, vd, cf, ph, pos, covariates_df=cov, group_s=gr, **kwargs
        )
        assert not z.duplicated(["group_id", "variant_id"]).any()
        assert not z.duplicated(["group_id", "rank"]).any()
    z.to_csv(file, sep="\t", index=False)
    qa = dict(
        validation_context=conditional_context,
        tissue=a.tissue,
        mode=a.mode,
        chrom=a.chrom,
        signals=len(z),
        genes=z.group_id.nunique(),
        seconds=time.time() - start,
    )
    file.with_suffix(".json").write_text(json.dumps(qa))
    print(json.dumps(qa), flush=True)
elif a.stage == "finalize":
    report = []
    for mode in MODES:
        folder = T / mode
        for c in range(1, 30):
            require_report(folder / ("chr" + str(c) + ".json"), conditional_context)
        z = pd.concat(
            [
                pd.read_csv(folder / ("chr" + str(c) + ".tsv"), sep="\t")
                for c in range(1, 30)
            ],
            ignore_index=True,
        )
        assert not z.duplicated(["group_id", "variant_id"]).any()
        z.to_csv(T / (mode + "_independent.tsv"), sep="\t", index=False)
        report.append(
            dict(
                tissue=a.tissue,
                configuration=mode,
                signals=len(z),
                genes=z.group_id.nunique(),
            )
        )
    pd.DataFrame(report).to_csv(T / "conditional_summary.tsv", sep="\t", index=False)
    (T / "COMPLETE.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report), flush=True)
