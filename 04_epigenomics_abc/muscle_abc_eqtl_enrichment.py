"""Evaluate fine-mapped cis-molQTL enrichments across ABC enhancers and chromatin predictors."""
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path("/path/to/workspace/epigenomics/muscle_e2g")
EQTL_DIR = ROOT / "eqtl_benchmark"
EQTL_DIR.mkdir(parents=True, exist_ok=True)
AUTOSOMES = {f"chr{i}" for i in range(1, 30)}

def load_iv(bed_path):
    iv = defaultdict(list)
    with open(bed_path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            c, s, e = line.split("\t")[:3]
            iv[c].append((int(s), int(e)))
    out = {}
    for c, lst in iv.items():
        lst.sort()
        out[c] = (np.array([x[0] for x in lst], dtype=np.int64), np.array([x[1] for x in lst], dtype=np.int64))
    return out

def in_iv(chrs, pos1, iv):
    pos0 = pos1 - 1
    hit = np.zeros(len(pos0), dtype=bool)
    for c, (s, e) in iv.items():
        m = chrs == c
        if not np.any(m):
            continue
        p = pos0[m]
        idx = np.searchsorted(s, p, side="right") - 1
        ok = np.zeros(len(p), dtype=bool)
        v = idx >= 0
        ok[v] = p[v] < e[idx[v]]
        hit[m] = ok
    return hit

def map_snps_enh(chrs, pos1, enh_df):
    pos0 = pos1 - 1
    out = np.full(len(pos0), -1, dtype=np.int32)
    for c, grp in enh_df.groupby("chr"):
        m = chrs == c
        if not np.any(m):
            continue
        es = grp["start"].to_numpy(dtype=np.int64)
        ee = grp["end"].to_numpy(dtype=np.int64)
        eids = grp["enh_id"].to_numpy(dtype=np.int32)
        order = np.argsort(es)
        es, ee, eids = es[order], ee[order], eids[order]
        p = pos0[m]
        idx = np.searchsorted(es, p, side="right") - 1
        res = np.full(len(p), -1, dtype=np.int32)
        v = idx >= 0
        ok = np.zeros(len(p), dtype=bool)
        ok[v] = p[v] < ee[idx[v]]
        res[ok] = eids[idx[ok]]
        out[m] = res
    return out

def compute_enrichment_curve(method_name, enh_max_scores, eqtl_enh_scores, eqtl_pair_scores, eqtl_valid, bg_enh_scores, n_bg_total, thresholds):
    rows = []
    n_qtl = len(eqtl_enh_scores)
    for t in thresholds:
        bg_in = int(np.sum(bg_enh_scores >= t))
        bg_rate = bg_in / n_bg_total
        qtl_ov = int(np.sum(eqtl_enh_scores >= t))
        qtl_link = int(np.sum((eqtl_pair_scores >= t) & eqtl_valid))
        rec_tot = qtl_ov / n_qtl
        rec_link = qtl_link / n_qtl
        enr = (rec_tot / bg_rate) if bg_rate > 0 else np.nan
        prec_link = (qtl_link / qtl_ov) if qtl_ov > 0 else np.nan
        n_active_enh = int(np.sum(enh_max_scores >= t))
        rows.append(
            {
                "method": method_name,
                "threshold": float(t),
                "n_active_enhancers": n_active_enh,
                "n_bg_distal_overlap": bg_in,
                "n_bg_distal_total": int(n_bg_total),
                "bg_overlap_frac": bg_rate,
                "n_eqtl_distal_total": int(n_qtl),
                "n_eqtl_overlap_enh": qtl_ov,
                "n_eqtl_linked_true_eGene": qtl_link,
                "recall_enhancer_overlap": rec_tot,
                "recall_target_gene_linking": rec_link,
                "precision_given_overlap": prec_link,
                "enrichment_over_bg": enr,
            }
        )
    return rows

def main():
    print("1. Loading genomewide_with_loco_scores.tsv.gz & building gene TSS lookup...", flush=True)
    df = pd.read_pickle(ROOT / "loco_ablation" / "genomewide_with_loco_scores.pkl")
    df["TargetGene_clean"] = df["TargetGeneEnsembl_ID"].astype(str).str.split(".").str[0]

    df_auto = df[(df["chr"].isin(AUTOSOMES)) & (df["class"] != "promoter") & (~df["isSelfPromoter"])].copy()
    enh_meta = df_auto[["name", "chr", "start", "end", "enhChromHMM_State", "enhCTCF_peak", "enhHMR", "enhTS_HMR", "enhAnyLoopAnchor", "enhChromHMM_ActiveEnh", "enhChromHMM_Polycomb"]].drop_duplicates("name").reset_index(drop=True)
    enh_meta["enh_id"] = np.arange(len(enh_meta), dtype=np.int32)
    name_to_id = dict(zip(enh_meta["name"], enh_meta["enh_id"]))

    df_auto["enh_id"] = df_auto["name"].map(name_to_id).to_numpy(dtype=np.int32)
    n_enh = len(enh_meta)

    df_auto["Nearest_InvDist.Score"] = 1.0 / (df_auto["distance"].clip(lower=1.0) + 1.0)

    METHODS = [
        ("ABC_10HuaxiATAC_HiC", "ABC.Score", 0.025),
        ("Nearest_InvDist", "Nearest_InvDist.Score", None),
        ("gABC_STARE_10HuaxiATAC", "gABC.Score", 0.025),
        ("ENCODE_rE2G_Core_Pretrained", "ENCODE_rE2G_Core.Score", 0.259),
        ("RouteB_Cattle7Omics_LOCO", "Cattle_Muscle_7Omics_LOCO.Score", None),
        ("RouteB_DistalV2G_LOCO", "Cattle_Muscle_V2G_LOCO.Score", None),
    ]

    gmap_df = pd.read_csv(ROOT / "ref" / "gene_id_name_map.tsv", sep="\t")
    gmap_df["Ensembl_clean"] = gmap_df["Ensembl_ID"].astype(str).str.split(".").str[0]
    gene_tss_lookup = gmap_df.groupby("Ensembl_clean").first()[["chr", "TSS"]].to_dict("index")

    print("2. Loading SuSiE fine-mapped 7-modality molQTLs and mapping distal non-coding enhancers...", flush=True)
    iv_excl = load_iv(ROOT / "ref" / "distal_noncoding_exclusion_mask.bt.bed")
    qtl_df = pd.read_csv(ROOT / "qtl_inputs" / "susie_muscle_7modalities_cs_pip005.tsv.gz", sep="\t", low_memory=False)
    qtl_auto = qtl_df[qtl_df["chr"].isin(AUTOSOMES)].copy()
    qtl_auto_dist = qtl_auto[~in_iv(qtl_auto["chr"].to_numpy(), qtl_auto["pos"].to_numpy(dtype=np.int64), iv_excl)].copy()

    dists = []
    for c, pos, gid in zip(qtl_auto_dist["chr"], qtl_auto_dist["pos"], qtl_auto_dist["gene_id"].astype(str)):
        gm = gene_tss_lookup.get(gid)
        if gm is not None and gm["chr"] == c:
            dists.append(abs(int(pos) - int(gm["TSS"])))
        else:
            dists.append(np.nan)
    qtl_auto_dist["dist_to_tss"] = dists
    qtl_auto_dist["enh_id"] = map_snps_enh(qtl_auto_dist["chr"].to_numpy(), qtl_auto_dist["pos"].to_numpy(dtype=np.int64), enh_meta)

    eqtl_050 = qtl_auto_dist[(qtl_auto_dist["modality"] == "eQTL") & (qtl_auto_dist["pip"] >= 0.50) & (qtl_auto_dist["dist_to_tss"].notna()) & (qtl_auto_dist["dist_to_tss"] <= 5_000_000)].drop_duplicates(["variant_id", "gene_id"]).copy()
    eqtl_080 = eqtl_050[eqtl_050["pip"] >= 0.80].copy()
    print(f"  Evaluated distal non-coding autosomal eQTLs within 5Mb: PIP>=0.50 n={len(eqtl_050):,}; PIP>=0.80 n={len(eqtl_080):,}", flush=True)

    valid_qtl_eids = set(qtl_auto_dist.loc[qtl_auto_dist["enh_id"] >= 0, "enh_id"].to_numpy().tolist())
    df_qtl_sub = df_auto[df_auto["enh_id"].isin(valid_qtl_eids)]

    prior_path = Path("/path/to/workspace/epigenomics/abc/ABC/results_cattle_genome_muscle_hic/HX_Muscle/Predictions/EnhancerPredictionsAllPutative.tsv.gz")
    prior_enh_meta = None
    prior_pair_scores = {}
    prior_enh_max = None
    if prior_path.exists():
        print("  Loading baseline (3-sample ATAC + Hi-C) ABC predictions...", flush=True)
        pr_df = pd.read_csv(prior_path, sep="\t", usecols=["chr", "start", "end", "name", "class", "TargetGeneEnsembl_ID", "isSelfPromoter", "distance", "ABC.Score"])
        pr_df = pr_df[(pr_df["chr"].isin(AUTOSOMES)) & (pr_df["class"] != "promoter") & (~pr_df["isSelfPromoter"])].copy()
        pr_df["TargetGene_clean"] = pr_df["TargetGeneEnsembl_ID"].astype(str).str.split(".").str[0]
        prior_enh_meta = pr_df[["name", "chr", "start", "end"]].drop_duplicates("name").reset_index(drop=True)
        prior_enh_meta["enh_id"] = np.arange(len(prior_enh_meta), dtype=np.int32)
        p_map = dict(zip(prior_enh_meta["name"], prior_enh_meta["enh_id"]))
        pr_df["enh_id"] = pr_df["name"].map(p_map).to_numpy(dtype=np.int32)
        prior_enh_max = np.zeros(len(prior_enh_meta), dtype=np.float64)
        np.maximum.at(prior_enh_max, pr_df["enh_id"].to_numpy(), pr_df["ABC.Score"].to_numpy(dtype=np.float64))
        pr_qtl_eids = map_snps_enh(eqtl_050["chr"].to_numpy(), eqtl_050["pos"].to_numpy(dtype=np.int64), prior_enh_meta)
        valid_pr_qtl_eids = set(pr_qtl_eids[pr_qtl_eids >= 0].tolist())
        pr_qtl_sub = pr_df[pr_df["enh_id"].isin(valid_pr_qtl_eids)]
        for eid, g, sc in zip(pr_qtl_sub["enh_id"].to_numpy(), pr_qtl_sub["TargetGene_clean"].to_numpy(), pr_qtl_sub["ABC.Score"].to_numpy(dtype=np.float64)):
            k = (eid, g)
            if k not in prior_pair_scores or sc > prior_pair_scores[k]:
                prior_pair_scores[k] = float(sc)
        del pr_df, pr_qtl_sub

    print(f"3. Building enhancer max scores (all {len(df_auto):,} pairs) & pair maps (filtered to {len(df_qtl_sub):,} QTL-overlapping rows)...", flush=True)
    enh_max = {}
    pair_score_maps = {}
    for mname, col, _ in METHODS:
        vals_all = df_auto[col].fillna(0.0).to_numpy(dtype=np.float64)
        mx = np.zeros(n_enh, dtype=np.float64)
        np.maximum.at(mx, df_auto["enh_id"].to_numpy(), vals_all)
        enh_max[mname] = mx
        vals_sub = df_qtl_sub[col].fillna(0.0).to_numpy(dtype=np.float64)
        pmap = {}
        for eid, g, sc in zip(df_qtl_sub["enh_id"].to_numpy(), df_qtl_sub["TargetGene_clean"].to_numpy(), vals_sub):
            k = (eid, g)
            if k not in pmap or sc > pmap[k]:
                pmap[k] = float(sc)
        pair_score_maps[mname] = pmap

    print("4. Filtering 11.68M background Muscle SNPs to distal non-coding universe...", flush=True)
    bg_df = pd.read_csv(
        "/path/to/workspace/hic_joint_inputs/muscle_snp_af.tsv.gz",
        sep="\t",
        header=None,
        names=["chr", "pos", "af"],
        dtype={"chr": str, "pos": np.int64, "af": np.float32},
    )
    bg_df["chr"] = "chr" + bg_df["chr"].astype(str)
    bg_df = bg_df[bg_df["chr"].isin(AUTOSOMES)].copy()
    bg_dist = bg_df[~in_iv(bg_df["chr"].to_numpy(), bg_df["pos"].to_numpy(), iv_excl)].copy()
    n_bg_total = len(bg_dist)
    bg_enh_id = map_snps_enh(bg_dist["chr"].to_numpy(), bg_dist["pos"].to_numpy(), enh_meta)
    bg_in = bg_enh_id >= 0
    bg_enh_id_pos = bg_enh_id[bg_in]
    print(f"  Distal non-coding autosomal background SNPs: {n_bg_total:,} (in 10-ATAC enhancers: {int(np.sum(bg_in)):,}, {np.mean(bg_in)*100:.2f}%)", flush=True)

    if prior_enh_meta is not None:
        bg_prior_id = map_snps_enh(bg_dist["chr"].to_numpy(), bg_dist["pos"].to_numpy(), prior_enh_meta)
        bg_prior_pos = bg_prior_id[bg_prior_id >= 0]

    print("5. Computing Enrichment-Recall curves on SuSiE fine-mapped eQTLs (PIP>=0.50 & PIP>=0.80)...", flush=True)

    expr_meta = gmap_df[(gmap_df["chr"].isin(AUTOSOMES)) & (gmap_df["in_huaxi430_rnaseq"] == 1)].copy()
    near_by_chr = {c: (grp["TSS"].to_numpy(dtype=np.int64), grp["Ensembl_clean"].to_numpy()) for c, grp in expr_meta.groupby("chr")}
    n_nearest_global = 0
    for c, pos, gid in zip(eqtl_050["chr"], eqtl_050["pos"], eqtl_050["gene_id"].astype(str)):
        tss_c, gids_c = near_by_chr[c]
        best_g = gids_c[int(np.argmin(np.abs(tss_c - int(pos))))]
        if best_g == gid:
            n_nearest_global += 1
    print(f"  Reference Global Nearest Expressed Gene (all distal PIP>=0.50 SNPs, 1x enrichment): {n_nearest_global}/{len(eqtl_050)} ({n_nearest_global/len(eqtl_050)*100:.2f}%)", flush=True)

    curve_rows = []
    key_rows = []
    for subset_name, eq in [("eQTL_PIP050", eqtl_050), ("eQTL_PIP080", eqtl_080)]:
        eids = eq["enh_id"].to_numpy()
        gids = eq["gene_id"].astype(str).to_numpy()
        valid_enh = eids >= 0
        for mname, col, off_thresh in METHODS:
            mx = enh_max[mname]
            pmap = pair_score_maps[mname]
            eq_enh_sc = np.where(valid_enh, mx[np.maximum(0, eids)], -1.0)
            eq_pair_sc = np.array([pmap.get((eid, gid), -1.0) if eid >= 0 else -1.0 for eid, gid in zip(eids, gids)], dtype=np.float64)
            bg_sc = mx[bg_enh_id_pos]
            pos_vals = mx[mx > 0]
            q_grid = np.unique(np.quantile(pos_vals, np.linspace(0.0, 0.999, 120)))
            if off_thresh is not None:
                q_grid = np.unique(np.append(q_grid, off_thresh))
            rows = compute_enrichment_curve(mname, mx, eq_enh_sc, eq_pair_sc, valid_enh, bg_sc, n_bg_total, q_grid)
            for r in rows:
                r["qtl_subset"] = subset_name
                curve_rows.append(r)

            if off_thresh is not None:
                best_r = min(rows, key=lambda x: abs(x["threshold"] - off_thresh))
                best_r = dict(best_r)
                best_r["threshold_rule"] = f"official_{off_thresh}"
            else:
                target_bg = [x["bg_overlap_frac"] for x in key_rows if x["qtl_subset"] == subset_name and x["method"] == "ABC_10HuaxiATAC_HiC"][0]
                best_r = min(rows, key=lambda x: abs(x["bg_overlap_frac"] - target_bg))
                best_r = dict(best_r)
                best_r["threshold_rule"] = "matched_bg_footprint_to_ABC025"
            key_rows.append(best_r)

        if prior_enh_meta is not None:
            pr_eids = map_snps_enh(eq["chr"].to_numpy(), eq["pos"].to_numpy(dtype=np.int64), prior_enh_meta)
            pr_valid = pr_eids >= 0
            eq_pr_enh_sc = np.where(pr_valid, prior_enh_max[np.maximum(0, pr_eids)], -1.0)
            eq_pr_pair_sc = np.array([prior_pair_scores.get((eid, gid), -1.0) if eid >= 0 else -1.0 for eid, gid in zip(pr_eids, gids)], dtype=np.float64)
            bg_pr_sc = prior_enh_max[bg_prior_pos]
            q_grid = np.unique(np.append(np.quantile(prior_enh_max[prior_enh_max > 0], np.linspace(0.0, 0.999, 120)), 0.025))
            rows = compute_enrichment_curve("Baseline_ABC_3ATAC_HiC", prior_enh_max, eq_pr_enh_sc, eq_pr_pair_sc, pr_valid, bg_pr_sc, n_bg_total, q_grid)
            for r in rows:
                r["qtl_subset"] = subset_name
                curve_rows.append(r)
            best_r = min(rows, key=lambda x: abs(x["threshold"] - 0.025))
            best_r = dict(best_r)
            best_r["threshold_rule"] = "official_0.025"
            key_rows.append(best_r)

    pd.DataFrame(curve_rows).to_csv(EQTL_DIR / "eqtl_enrichment_recall_curves.tsv.gz", sep="\t", index=False, compression="gzip", float_format="%.6g")
    key_df = pd.DataFrame(key_rows)
    key_df.to_csv(EQTL_DIR / "eqtl_key_thresholds_comparison.tsv", sep="\t", index=False, float_format="%.6g")
    print("\n=== KEY THRESHOLD BENCHMARK (PIP>=0.50 & PIP>=0.80) ===")
    print(key_df[["qtl_subset", "method", "threshold", "threshold_rule", "n_eqtl_overlap_enh", "n_eqtl_linked_true_eGene", "recall_enhancer_overlap", "recall_target_gene_linking", "precision_given_overlap", "enrichment_over_bg"]].to_string(index=False))

    print("\n5. Computing distance-stratified Recall (0.5-10kb, 10-100kb, 100-250kb, 250kb-5Mb) on PIP>=0.50...", flush=True)
    dist_bins = [
        ("0.5-10kb", 0, 10_000),
        ("10-100kb", 10_000, 100_000),
        ("100-250kb", 100_000, 250_000),
        ("250kb-5Mb", 250_000, 5_000_000),
        ("All_0.5kb-5Mb", 0, 5_000_000),
    ]
    strat_rows = []
    t_lookup = dict(zip(key_df[key_df["qtl_subset"] == "eQTL_PIP050"]["method"], key_df[key_df["qtl_subset"] == "eQTL_PIP050"]["threshold"]))
    for mname, col, _ in METHODS:
        t = t_lookup[mname]
        mx = enh_max[mname]
        pmap = pair_score_maps[mname]
        for bname, dlo, dhi in dist_bins:
            sub = eqtl_050[(eqtl_050["dist_to_tss"] >= dlo) & (eqtl_050["dist_to_tss"] < dhi)]
            if bname == "All_0.5kb-5Mb":
                sub = eqtl_050
            n_sub = len(sub)
            if n_sub == 0:
                continue
            seids = sub["enh_id"].to_numpy()
            sgids = sub["gene_id"].astype(str).to_numpy()
            ov = sum(1 for eid in seids if eid >= 0 and mx[eid] >= t)
            lk = sum(1 for eid, gid in zip(seids, sgids) if eid >= 0 and pmap.get((eid, gid), -1.0) >= t)
            strat_rows.append(
                {
                    "method": mname,
                    "threshold": float(t),
                    "distance_bin": bname,
                    "n_variants": n_sub,
                    "n_overlap_enh": ov,
                    "n_linked_true_eGene": lk,
                    "recall_overlap": ov / n_sub,
                    "recall_linking": lk / n_sub,
                    "precision_given_overlap": (lk / ov) if ov > 0 else np.nan,
                }
            )
    pd.DataFrame(strat_rows).to_csv(EQTL_DIR / "eqtl_distance_stratified_recall.tsv", sep="\t", index=False, float_format="%.6g")

    print("\n6. Attributing ALL 7 Huaxi Muscle SuSiE molQTL modalities onto 7-omics Atlas...", flush=True)
    abc_t = 0.025
    e2g_t = 0.259
    loco_t = t_lookup["RouteB_Cattle7Omics_LOCO"]
    enh_meta["in_ABC025"] = enh_max["ABC_10HuaxiATAC_HiC"] >= abc_t
    enh_meta["in_ENCODE_rE2G_Core"] = enh_max["ENCODE_rE2G_Core_Pretrained"] >= e2g_t
    enh_meta["in_RouteB_LOCO"] = enh_max["RouteB_Cattle7Omics_LOCO"] >= loco_t

    bg_cand_frac = float(np.mean(bg_enh_id >= 0))
    bg_abc_frac = float(np.sum(enh_meta["in_ABC025"].to_numpy()[bg_enh_id_pos]) / n_bg_total)
    bg_e2g_frac = float(np.sum(enh_meta["in_ENCODE_rE2G_Core"].to_numpy()[bg_enh_id_pos]) / n_bg_total)
    bg_loco_frac = float(np.sum(enh_meta["in_RouteB_LOCO"].to_numpy()[bg_enh_id_pos]) / n_bg_total)

    mod_rows = []
    chmm_rows = []
    for mod in ["eQTL", "sQTL", "isoQTL", "stQTL", "eeQTL", "apaQTL", "edQTL"]:
        sub = qtl_auto_dist[(qtl_auto_dist["modality"] == mod) & (qtl_auto_dist["pip"] >= 0.50)].drop_duplicates(["variant_id", "gene_id"]).copy()
        raw_050 = qtl_auto[(qtl_auto["modality"] == mod) & (qtl_auto["pip"] >= 0.50)].drop_duplicates(["variant_id", "gene_id"])
        n_raw = len(raw_050)
        n_dist = len(sub)
        if n_dist == 0:
            continue
        seids = sub["enh_id"].to_numpy()
        sgids = sub["gene_id"].astype(str).to_numpy()
        in_cand = seids >= 0
        sub_in = enh_meta.iloc[np.maximum(0, seids)].reset_index(drop=True)

        def rate(mask):
            return float(np.sum(in_cand & mask) / n_dist)

        r_cand = float(np.mean(in_cand))
        r_abc = rate(sub_in["in_ABC025"].to_numpy())
        r_e2g = rate(sub_in["in_ENCODE_rE2G_Core"].to_numpy())
        r_loco = rate(sub_in["in_RouteB_LOCO"].to_numpy())
        r_hmr = rate(sub_in["enhHMR"].to_numpy() > 0)
        r_ctcf = rate(sub_in["enhCTCF_peak"].to_numpy() > 0)
        r_loop = rate(sub_in["enhAnyLoopAnchor"].to_numpy() > 0)

        pmap_abc = pair_score_maps["ABC_10HuaxiATAC_HiC"]
        pmap_e2g = pair_score_maps["ENCODE_rE2G_Core_Pretrained"]
        link_abc = sum(1 for eid, gid in zip(seids, sgids) if eid >= 0 and pmap_abc.get((eid, gid), -1.0) >= abc_t)
        link_e2g = sum(1 for eid, gid in zip(seids, sgids) if eid >= 0 and pmap_e2g.get((eid, gid), -1.0) >= e2g_t)

        a = int(np.sum(in_cand & sub_in["in_ABC025"].to_numpy()))
        b = n_dist - a
        c_bg = int(np.sum(enh_meta["in_ABC025"].to_numpy()[bg_enh_id_pos]))
        d_bg = n_bg_total - c_bg
        or_abc, p_abc = fisher_exact([[a, b], [c_bg, d_bg]], alternative="greater")

        mod_rows.append(
            {
                "modality": mod,
                "n_autosomal_pip050": n_raw,
                "n_distal_noncoding_pip050": n_dist,
                "frac_distal_noncoding": n_dist / max(1, n_raw),
                "frac_in_ATAC_candidate": r_cand,
                "enr_ATAC_candidate": r_cand / bg_cand_frac,
                "frac_in_ABC025": r_abc,
                "enr_ABC025": r_abc / bg_abc_frac,
                "fisher_p_ABC025": p_abc,
                "frac_in_ENCODE_rE2G_Core": r_e2g,
                "enr_ENCODE_rE2G_Core": r_e2g / bg_e2g_frac,
                "frac_in_RouteB_LOCO": r_loco,
                "enr_RouteB_LOCO": r_loco / bg_loco_frac,
                "frac_in_WGBS_HMR": r_hmr,
                "frac_in_CTCF_peak": r_ctcf,
                "frac_in_HiCLoopAnchor": r_loop,
                "n_linked_own_gene_ABC025": link_abc,
                "n_linked_own_gene_Core259": link_e2g,
            }
        )
        if np.any(in_cand):
            st_counts = sub_in.loc[in_cand, "enhChromHMM_State"].value_counts()
            n_cov = int(np.sum(in_cand))
            for st_name, cnt in st_counts.items():
                chmm_rows.append({"modality": mod, "chromhmm_state": st_name, "count": int(cnt), "frac_of_enh_overlaps": float(cnt / n_cov)})

    mod_df = pd.DataFrame(mod_rows)
    mod_df.to_csv(EQTL_DIR / "molqtl_7modalities_atlas_attribution.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(chmm_rows).to_csv(EQTL_DIR / "molqtl_7modalities_chromhmm_breakdown.tsv", sep="\t", index=False, float_format="%.6g")
    print("\n=== 7-MODALITY DISTAL NON-CODING SuSiE PIP>=0.50 ATTRIBUTION ===")
    print(mod_df[["modality", "n_autosomal_pip050", "n_distal_noncoding_pip050", "frac_in_ABC025", "enr_ABC025", "fisher_p_ABC025", "frac_in_ENCODE_rE2G_Core", "enr_ENCODE_rE2G_Core", "frac_in_WGBS_HMR", "n_linked_own_gene_ABC025"]].to_string(index=False))
    print("STEP5_3_EQTL_ENRICHMENT_DONE")

if __name__ == "__main__":
    main()
