"""Fit tissue-GRM REML mixed models for LAP3 constitutive exon stability, REMBRANDTS, and intronic iQTLs."""
import os as _molqtl_os
def _molqtl_env(name: str) -> str:
    val = _molqtl_os.environ.get(name, "").strip()
    if not val:
        raise RuntimeError(f"Missing required environment variable: {name}")
    return val

import os
os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
from pathlib import Path
import json, subprocess, tempfile
import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import norm, rankdata, spearmanr

P = Path(f"{_molqtl_env('MOLQTL_DATA_ROOT')}/huaxi_molqtl")
O = P / "lap3_nmd"
GID = "ENSBTAG00000005989"

def basis(x: np.ndarray) -> np.ndarray:
    u, s, _ = np.linalg.svd(x, full_matrices=False)
    return u[:, s > s.max() * 1e-9]

def rank_int(x: np.ndarray) -> np.ndarray:
    mask = np.isfinite(x)
    out = np.full(len(x), np.nan, dtype=float)
    r = rankdata(x[mask], method="average")
    out[mask] = norm.ppf((r - 0.375) / (len(r) + 0.25))
    return out

def fit_reml_verified(y, g, nuisance, ev, U):
    B = basis(nuisance)
    gres = g - B @ (B.T @ g)
    if np.var(gres) < 1e-8:
        return dict(status="collinear", beta=np.nan, se=np.nan, ci_low=np.nan, ci_high=np.nan, p=np.nan,
                    h2_residual=np.nan, n=int(len(y)), nuisance_rank=int(B.shape[1]), gls_verified=False,
                    predictor_residual_var=float(np.var(gres)))
    X = np.column_stack([g, B])
    xr = U.T @ X
    yr = U.T @ y
    n, p = X.shape

    def obj_fn(h, details=False):
        v = 1.0 - h + h * ev
        w = 1.0 / v
        A = xr.T @ (w[:, None] * xr)
        b = np.linalg.solve(A, xr.T @ (w * yr))
        r = yr - xr @ b
        s2 = float(r @ (w * r)) / (n - p)
        sg, ld = np.linalg.slogdet(A)
        if sg <= 0:
            return np.inf
        val = (n - p) * np.log(s2) + np.log(v).sum() + ld
        return (b, s2 * np.linalg.inv(A), val) if details else val

    opt = minimize_scalar(obj_fn, bounds=(0.0, 0.9999), method="bounded", options={"xatol": 1e-6})
    h = min([0.0, float(opt.x), 0.9999], key=obj_fn)
    b, Vcov, _ = obj_fn(h, True)
    se = float(np.sqrt(Vcov[0, 0]))
    be = float(b[0])
    pval = float(2.0 * norm.sf(abs(be / se)))
    Vmat = (U * (1.0 - h + h * ev)) @ U.T
    direct = np.linalg.solve(X.T @ np.linalg.solve(Vmat, X), X.T @ np.linalg.solve(Vmat, y))
    assert np.allclose(direct, b, rtol=1e-6, atol=1e-7)
    return dict(status="estimated", beta=be, se=se, ci_low=be - 1.9599639845 * se, ci_high=be + 1.9599639845 * se,
                p=pval, h2_residual=h, n=int(n), nuisance_rank=int(B.shape[1]), gls_verified=True,
                predictor_residual_var=float(np.var(gres)))

def load_grm(t, chip_ids):
    pre = Path(f"{_molqtl_env('MOLQTL_DATA_ROOT')}/molQTL/{t}/{t}")
    ki = pd.read_csv(str(pre) + ".grm.id", sep=r"\s+", header=None, dtype=str)
    n = len(ki)
    tri = np.tril_indices(n)
    K = np.zeros((n, n))
    kv = np.fromfile(str(pre) + ".grm.bin", "<f4")
    K[tri] = kv; K[(tri[1], tri[0])] = kv
    col = [c for c in ki.columns if set(chip_ids) <= set(ki[c])][-1]
    ix = pd.Index(ki[col]).get_indexer(chip_ids)
    assert (ix >= 0).all()
    K = K[np.ix_(ix, ix)]
    return K / np.diag(K).mean()

def main():
    df_all = pd.read_csv(O / "data/ws1_lap3_732_counts.tsv", sep="\t")
    anchors = [
        ("chr6:37183090", 37183090, "stQTL_lead"),
        ("chr6:37166897", 37166897, "sQTL_lead"),
        ("chr6:37159778", 37159778, "joint_eQTL_isoQTL_lead"),
        ("chr6:37151618", 37151618, "marginal_eQTL_lead"),
        ("chr6:37571208", 37571208, "jointcov_sQTL_lead"),
    ]

    model_rows = []
    audit_info = {}
    merged_samples = []

    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        for t in ["muscle", "liver"]:
            J = P / "joint_mapping" / t
            ph = pd.read_pickle(J / "phenotypes.pkl")
            chips = list(ph.columns)
            cov_joint = pd.read_pickle(J / "covariates.pkl").loc[chips]
            cov_st_df = pd.read_csv(P / f"conditional_signals/{t}/stQTL/covariates.tsv", sep="\t", index_col=0).T.loc[chips]
            cov_eq_df = pd.read_csv(P / f"conditional_signals/{t}/eQTL/covariates.tsv", sep="\t", index_col=0).T.loc[chips]

            vcf = f"{_molqtl_env('MOLQTL_DATA_ROOT')}/molQTL/{t}/{t}.phased.vcf.gz"
            vcf_hdr = subprocess.check_output([f"{_molqtl_env('MOLQTL_WORK_HOME')}/software/bcftools/bin/bcftools", "query", "-l", vcf], text=True).splitlines()
            lines = subprocess.check_output([f"{_molqtl_env('MOLQTL_WORK_HOME')}/software/bcftools/bin/bcftools", "view", "-H", "-r", "6:37151000-37572000", vcf], text=True).splitlines()
            geno = {}
            allele_info = {}
            want_pos = {p for _, p, _ in anchors}
            for l in lines:
                parts = l.split("\t")
                pos = int(parts[1])
                if pos not in want_pos:
                    continue
                gts = [x.split(":")[0] for x in parts[9:]]
                dos = pd.Series([int(g[0]) + int(g[2]) if len(g) >= 3 and g[0] in "01" and g[2] in "01" else np.nan for g in gts], index=vcf_hdr)
                geno[f"chr6:{pos}"] = dos.loc[chips].to_numpy(float)
                allele_info[f"chr6:{pos}"] = f"{parts[3]}>{parts[4]}"

            sm = pd.read_csv(P / "locus_lmm/read_validation/read_sample_manifest.tsv", sep="\t", dtype=str)
            sm = sm[sm.tissue.eq(t)][["chip_id", "sample_id"]].drop_duplicates().set_index("chip_id").loc[chips]
            sub = df_all[df_all.tissue.eq(t)].set_index("sample_id").loc[sm.sample_id].copy()
            sub.index = chips
            sub["chip_id"] = chips
            sub["sample_id"] = sm.sample_id.tolist()
            sub["orig_pub_stQTL"] = ph.loc["stQTL|" + GID].to_numpy(float)
            sub["orig_pub_eQTL"] = ph.loc["eQTL|" + GID].to_numpy(float)
            sq_key = "sQTL|ENSBTAG00000005989__6_37151070_37163239_clu_36673_+"
            sub["orig_pub_sQTL"] = ph.loc[sq_key].to_numpy(float) if sq_key in ph.index else np.nan
            for vid, _, _ in anchors:
                sub["dos_" + vid.replace(":", "_")] = geno[vid]

            has_stab = sub.stability_bed_val.notna()
            calc_ratio = sub.orig_exonic_lap3 / sub.orig_intronic_lap3.replace(0, np.nan)
            diff_ratio = np.abs(calc_ratio[has_stab] - sub.loc[has_stab, "stability_bed_val"]).max()
            min_in_kept = int(sub.loc[has_stab, "orig_intronic_lap3"].min())
            max_in_na = int(sub.loc[~has_stab, "orig_intronic_lap3"].max()) if (~has_stab).any() else -1
            rho_pub_calc = spearmanr(sub.orig_pub_stQTL, calc_ratio, nan_policy="omit").statistic

            ex_lib = sub.lib_exonic_assigned.to_numpy(float) / 1e6
            in_lib = sub.lib_intronic_assigned.to_numpy(float) / 1e6

            raw_traits = {}
            mask_in10 = sub.orig_intronic_lap3 >= 10
            mask_in10_con = sub.sort_fc_in_constit8 >= 5
            raw_traits["01_Orig_Published_stQTL"] = (sub.orig_pub_stQTL.to_numpy(float), False)
            raw_traits["02_Reprod_All13Exon_over_All12Intron_INT"] = (np.where(mask_in10, sub.sort_fc_ex_all13 / sub.sort_fc_in_all12.replace(0, np.nan), np.nan), True)
            raw_traits["03_Constit10Exon_over_All12Intron_INT_ge10"] = (np.where(mask_in10, sub.sort_fc_ex_constit10 / sub.sort_fc_in_all12.replace(0, np.nan), np.nan), True)
            raw_traits["03b_Constit10Exon_over_All12Intron_log2_all"] = (np.log2((sub.sort_fc_ex_constit10 + 1.0) / 1.684) - np.log2((sub.sort_fc_in_all12 + 1.0) / 23.439), True)
            raw_traits["04_Constit10Exon_over_Constit8Intron_INT"] = (np.where(mask_in10_con, sub.sort_fc_ex_constit10 / sub.sort_fc_in_constit8.replace(0, np.nan), np.nan), True)
            raw_traits["04b_Constit10Exon_over_Constit8Intron_log2_all"] = (np.log2((sub.sort_fc_ex_constit10 + 1.0) / 1.684) - np.log2((sub.sort_fc_in_constit8 + 1.0) / 12.188), True)
            raw_traits["05_DedupFrag_Constit10Exon_over_UnsplicedConstit8Intron_log2"] = (np.log2((sub.frag_ex_constit10_pure_exonic + 1.0) / 1.684) - np.log2((sub.frag_in_unspliced_constit8 + 1.0) / 12.188), True)
            y_ex_cpm = np.log2(sub.sort_fc_ex_constit10.to_numpy(float) / ex_lib + 0.1)
            y_in_all_cpm = np.log2(sub.sort_fc_in_all12.to_numpy(float) / in_lib + 0.05)
            y_in_con_cpm = np.log2(sub.frag_in_unspliced_constit8.to_numpy(float) / in_lib + 0.05)
            slope_remb = np.cov(y_ex_cpm, y_in_con_cpm)[0, 1] / np.var(y_in_con_cpm)
            remb_res = y_ex_cpm - slope_remb * y_in_con_cpm
            raw_traits["06_REMBRANDTS_Resid_Constit10Exon_given_UnsplConstit8Intron"] = (remb_res, True)
            raw_traits["07_Orig_Published_eQTL"] = (sub.orig_pub_eQTL.to_numpy(float), False)
            raw_traits["08_All13Exon_CPM"] = (np.log2(sub.sort_fc_ex_all13.to_numpy(float) / ex_lib + 0.1), True)
            raw_traits["09_Constit10Exon_CPM"] = (y_ex_cpm, True)
            raw_traits["10_Constit7_Upstream_E1_7_CPM"] = (np.log2(sub.sort_fc_ex_up7.to_numpy(float) / ex_lib + 0.1), True)
            raw_traits["11_Constit3_Downstream_E11_13_CPM"] = (np.log2(sub.sort_fc_ex_dn3.to_numpy(float) / ex_lib + 0.1), True)
            raw_traits["12_Skipped3_E8_10_CPM"] = (np.log2(sub.sort_fc_ex_skip3.to_numpy(float) / ex_lib + 0.1), True)
            raw_traits["13_Intron_All12_CPM_iQTL"] = (y_in_all_cpm, True)
            raw_traits["14_Intron_Constit8_CPM_iQTL"] = (np.log2(sub.sort_fc_in_constit8.to_numpy(float) / in_lib + 0.05), True)
            raw_traits["15_StrictUnspliced_Constit8_Intron_CPM_iQTL"] = (y_in_con_cpm, True)
            raw_traits["16_StrictUnspliced_All12_Intron_CPM_iQTL"] = (np.log2(sub.frag_in_unspliced_all12.to_numpy(float) / in_lib + 0.05), True)

            audit_info[t] = {
                "n_total": int(len(sub)),
                "n_orig_stability_nonNA": int(has_stab.sum()),
                "max_abs_diff_ratio_vs_stability_bed": float(diff_ratio),
                "min_orig_intron_kept_in_stability_bed": min_in_kept,
                "max_orig_intron_NA_in_stability_bed": max_in_na,
                "spearman_pub_stQTL_vs_raw_ratio": float(rho_pub_calc),
                "spearman_pub_stQTL_vs_constit10_ratio": float(spearmanr(sub.orig_pub_stQTL, sub.sort_fc_ex_constit10 / sub.sort_fc_in_all12.replace(0, np.nan), nan_policy="omit").statistic),
                "rembrandts_ols_slope_ex_on_in": float(slope_remb),
                "alleles": allele_info,
            }

            K_full = load_grm(t, chips)
            sub["trait_Constit10Exon_over_All12_INT"] = rank_int(raw_traits["03_Constit10Exon_over_All12Intron_INT_ge10"][0])
            sub["trait_Constit10Exon_over_Constit8_INT"] = rank_int(raw_traits["04_Constit10Exon_over_Constit8Intron_INT"][0])
            sub["trait_Constit10Exon_CPM_INT"] = rank_int(y_ex_cpm)
            sub["trait_UnsplConstit8_Intron_CPM_INT"] = rank_int(y_in_con_cpm)
            sub["trait_All12_Intron_CPM_INT"] = rank_int(y_in_all_cpm)
            merged_samples.append(sub)

            cov_sets = {
                "stQTL_cov_plus_depth": np.column_stack([np.ones(len(sub)), cov_st_df.to_numpy(float), np.log1p(sub.lib_exonic_assigned.to_numpy(float)), np.log1p(sub.lib_intronic_assigned.to_numpy(float))]),
                "eQTL_cov_plus_depth": np.column_stack([np.ones(len(sub)), cov_eq_df.to_numpy(float), np.log1p(sub.lib_exonic_assigned.to_numpy(float)), np.log1p(sub.lib_intronic_assigned.to_numpy(float))]),
                "joint_cov_plus_depth": np.column_stack([np.ones(len(sub)), cov_joint.to_numpy(float), np.log1p(sub.lib_exonic_assigned.to_numpy(float)), np.log1p(sub.lib_intronic_assigned.to_numpy(float))]),
            }
            in_all_z = rank_int(y_in_all_cpm)
            in_con_z = rank_int(y_in_con_cpm)

            for p_name, (vals, do_int) in raw_traits.items():
                y_norm = rank_int(vals) if do_int else vals.copy()
                mask = np.isfinite(y_norm)
                K_sub = K_full[np.ix_(mask, mask)]
                K_sub = K_sub / np.diag(K_sub).mean()
                ev, U = np.linalg.eigh(K_sub)
                ev = np.maximum(ev, 0.0)
                y_sub = y_norm[mask]
                y_sub = (y_sub - y_sub.mean()) / y_sub.std(ddof=1)

                for c_name, C_mat in cov_sets.items():
                    if c_name == "stQTL_cov_plus_depth" and not any(k in p_name for k in ("stQTL", "Intron", "REMBRANDTS", "Constit10Exon_CPM", "All13Exon_CPM")):
                        continue
                    if c_name == "eQTL_cov_plus_depth" and not any(k in p_name for k in ("eQTL", "CPM", "Intron", "REMBRANDTS")):
                        continue
                    for vid, _, role in anchors:
                        g_sub = geno[vid][mask]
                        res = fit_reml_verified(y_sub, g_sub, C_mat[mask], ev, U)
                        model_rows.append({
                            "tissue": t, "phenotype": p_name, "transform": "rank_INT_z",
                            "covariate_set": c_name, "variant_id": vid, "variant_role": role,
                            "allele": allele_info[vid], **res,
                        })
                        if p_name == "09_Constit10Exon_CPM" and c_name in ("stQTL_cov_plus_depth", "eQTL_cov_plus_depth"):
                            C_plus_in = np.column_stack([C_mat[mask], in_con_z[mask]])
                            res_c = fit_reml_verified(y_sub, g_sub, C_plus_in, ev, U)
                            model_rows.append({
                                "tissue": t, "phenotype": "09b_Constit10Exon_CPM_cond_UnsplConstit8Intron",
                                "transform": "rank_INT_z", "covariate_set": c_name,
                                "variant_id": vid, "variant_role": role, "allele": allele_info[vid], **res_c,
                            })
                        if p_name == "03_Constit10Exon_over_All12Intron_INT_ge10" and c_name == "stQTL_cov_plus_depth":
                            skip_pct = np.where((sub.j_skip_7_11 + sub.j_inc_7_8) > 0, sub.j_skip_7_11 / (sub.j_skip_7_11 + sub.j_inc_7_8), 0.0)[mask]
                            C_plus_sk = np.column_stack([C_mat[mask], skip_pct])
                            res_s = fit_reml_verified(y_sub, g_sub, C_plus_sk, ev, U)
                            model_rows.append({
                                "tissue": t, "phenotype": "03c_Constit10Exon_over_All12Intron_cond_BAMskip",
                                "transform": "rank_INT_z", "covariate_set": c_name,
                                "variant_id": vid, "variant_role": role, "allele": allele_info[vid], **res_s,
                            })

    res_df = pd.DataFrame(model_rows)
    res_df.to_csv(O / "tables/ws1_stqtl_iqtl_reml_models.tsv", sep="\t", index=False)
    pd.concat(merged_samples, ignore_index=True).to_csv(O / "tables/ws1_sample_level_phenotypes.tsv", sep="\t", index=False)
    (O / "tables/ws1_reproduction_and_formula_audit.json").write_text(json.dumps(audit_info, indent=2))

    print("=== WS1 REPRODUCTION AUDIT ===")
    print(json.dumps(audit_info, indent=2))
    print("\n=== WS1 HEAD-TO-HEAD SUMMARY (Muscle stQTL_lead chr6:37183090_A & sQTL_lead chr6:37166897_A) ===")
    mview = res_df[res_df.tissue.eq("muscle") & res_df.variant_id.isin(["chr6:37183090", "chr6:37166897", "chr6:37159778"]) & res_df.covariate_set.eq("stQTL_cov_plus_depth")]
    print(mview[["phenotype", "variant_id", "n", "beta", "se", "p", "h2_residual"]].to_string(index=False))
    print("\n=== WS1 LIVER SUMMARY ===")
    lview = res_df[res_df.tissue.eq("liver") & res_df.variant_id.isin(["chr6:37183090", "chr6:37166897", "chr6:37159778"]) & res_df.covariate_set.eq("stQTL_cov_plus_depth")]
    print(lview[["phenotype", "variant_id", "n", "beta", "se", "p", "h2_residual"]].to_string(index=False))

if __name__ == "__main__":
    main()
