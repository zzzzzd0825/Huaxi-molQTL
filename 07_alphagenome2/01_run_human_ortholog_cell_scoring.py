"""Score 1-Mb human orthologous variants across single-cell RNA and chromatin tracks with AlphaGenome 2."""
from __future__ import annotations

import importlib.resources
import json
import os
import random
import re
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import grpc
import numpy as np
import pandas as pd
from alphagenome.data import genome
from alphagenome.models.v2 import dna_client, variant_scorers
from dotenv import load_dotenv

ROOT_DIR = Path(r"/path/to/huaxi-molqtl")
BASE_DIR = ROOT_DIR / "outputs" / "alphagenome2"
RESULTS_DIR = BASE_DIR / "results"
CKPT_DIR = RESULTS_DIR / "checkpoints_armA"

REQUESTS_PATH = (
    ROOT_DIR
    / "outputs"
    / "figure_data/alphagenome1"
    / "alphagenome_inputs"
    / "prediction_requests.tsv"
)
ELIGIBILITY_PATH = (
    ROOT_DIR
    / "outputs"
    / "figure_data/alphagenome1"
    / "alphagenome_inputs"
    / "candidate_variant_eligibility.tsv"
)
AG1_SUMMARY_PATH = (
    ROOT_DIR
    / "outputs"
    / "figure_data/alphagenome1"
    / "summary"
    / "AlphaGenome_target_effect_summary.tsv"
)
CONDITIONS_PATH = RESULTS_DIR / "selected_cell_conditions.tsv"
ENV_PATH = Path.home() / ".env"

FOCAL_CANDIDATES = {"SMDT1", "LAP3", "LCORL", "NCAPG", "COQ3"}
MED28_GENE_ID = "ENSG00000118579"

def scrub_secret(text: str, secret: str) -> str:
    return text.replace(secret, "[REDACTED]") if secret else text

def safe_filename(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text)

def make_client(api_key: str, rpc_timeout_sec: int = 120) -> dna_client.DnaClient:
    cfg = json.loads(
        (
            importlib.resources.files("alphagenome")
            / "protos/v2/grpc_service_config.json"
        ).read_text(encoding="utf-8")
    )
    cfg["methodConfig"][0]["timeout"] = f"{int(rpc_timeout_sec)}s"
    channel = grpc.secure_channel(
        "dns:///gdmscience.googleapis.com:443",
        grpc.ssl_channel_credentials(),
        options=[
            ("grpc.max_send_message_length", -1),
            ("grpc.max_receive_message_length", -1),
            ("grpc.service_config", json.dumps(cfg)),
        ],
    )
    return dna_client.DnaClient(
        channel=channel,
        metadata=[("x-goog-api-key", api_key)],
    )

def select_scorers() -> tuple[list[Any], dict[str, bool]]:
    org_proto = dna_client.Organism.HOMO_SAPIENS.to_proto()
    scorers: list[Any] = []
    signed_map: dict[str, bool] = {}
    for key, scorer in variant_scorers.RECOMMENDED_VARIANT_SCORERS.items():
        if key in {"CHIP_TF", "CHIP_TF_ACTIVE"}:
            continue
        if org_proto not in variant_scorers.SUPPORTED_ORGANISMS[scorer.base_variant_scorer]:
            continue
        if scorer.requested_output in variant_scorers.CELL_CONDITIONING_ONLY_OUTPUT_TYPES:
            continue
        scorers.append(scorer)
        signed_map[str(scorer)] = bool(scorer.is_signed)
    if not (1 <= len(scorers) <= dna_client.MAX_VARIANT_SCORERS_PER_REQUEST):
        raise RuntimeError(f"Unexpected scorer count: {len(scorers)}")
    return scorers, signed_map

def load_arm_a_tasks() -> tuple[pd.DataFrame, pd.DataFrame]:
    req_df = pd.read_csv(REQUESTS_PATH, sep="\t")
    req_df = req_df[req_df["candidate_genes"].isin(FOCAL_CANDIDATES)].copy()

    elig_df = pd.read_csv(ELIGIBILITY_PATH, sep="\t")
    elig_df = elig_df[elig_df["eligible"].astype(str).str.lower() == "true"].copy()
    elig_df["projection_ref_flip_bool"] = (
        elig_df["projection_ref_flip"].astype(str).str.lower() == "true"
    )

    merged = req_df.merge(
        elig_df[
            [
                "gene",
                "cow_site",
                "human_gene_id",
                "gene_strand",
                "orthology_evidence",
                "qtl_types",
                "min_native_qtl_P",
                "human_variant",
                "projection_ref_flip_bool",
            ]
        ],
        left_on=["candidate_genes", "cow_sites"],
        right_on=["gene", "cow_site"],
        how="left",
        validate="one_to_one",
    )
    if merged["human_gene_id"].isna().any():
        missing = merged.loc[merged["human_gene_id"].isna(), "request_id"].tolist()
        raise RuntimeError(f"Missing eligibility metadata for requests: {missing}")

    cond_df = pd.read_csv(CONDITIONS_PATH, sep="\t")
    return merged, cond_df

def score_single_pair(
    api_key: str,
    req_row: dict[str, Any],
    cond_row: dict[str, Any],
    scorers: list[Any],
    signed_map: dict[str, bool],
) -> Path:
    request_id = str(req_row["request_id"])
    condition = str(cond_row["condition"])
    out_path = CKPT_DIR / f"{request_id}__{safe_filename(condition)}.tsv.gz"
    if out_path.exists() and out_path.stat().st_size > 100:
        return out_path

    iv = genome.Interval(
        str(req_row["chromosome"]),
        int(req_row["start0"]),
        int(req_row["end0"]),
    )
    var = genome.Variant(
        str(req_row["chromosome"]),
        int(req_row["position1"]),
        str(req_row["reference"]),
        str(req_row["alternate"]),
    )

    last_err: str = ""
    client = make_client(api_key, rpc_timeout_sec=120)
    for attempt in range(4):
        try:
            anndatas = client.score_variant(
                interval=iv,
                variant=var,
                condition=condition,
                variant_scorers=scorers,
            )
            tidy = variant_scorers.tidy_scores(
                anndatas,
                match_gene_strand=True,
                include_extended_metadata=True,
            )
            if tidy is None or tidy.empty:
                raise RuntimeError("tidy_scores returned empty DataFrame")

            df = tidy.copy()
            df["request_id"] = request_id
            df["candidate_gene"] = str(req_row["candidate_genes"])
            df["cow_site"] = str(req_row["cow_sites"])
            df["human_variant_expected"] = str(req_row["human_variant"])
            df["target_human_gene_id"] = str(req_row["human_gene_id"])
            df["projection_ref_flip"] = bool(req_row["projection_ref_flip_bool"])
            df["orthology_evidence"] = str(req_row["orthology_evidence"])
            df["condition"] = condition
            df["short_label"] = str(cond_row["short_label"])
            df["lineage_group"] = str(cond_row["lineage_group"])
            df["armB_core6"] = bool(cond_row["armB_core6"])
            df["display_order"] = int(cond_row["display_order"])

            df["gene_id_base"] = df["gene_id"].fillna("").astype(str).str.split(".").str[0]
            df["is_signed_scorer"] = df["variant_scorer"].map(signed_map).fillna(False).astype(bool)
            flip_mask = df["is_signed_scorer"] & df["projection_ref_flip"]
            df["cattle_signed_raw_score"] = np.where(
                flip_mask,
                -df["raw_score"].astype(float),
                df["raw_score"].astype(float),
            )

            tmp_path = out_path.with_suffix(".tmp.gz")
            df.to_csv(tmp_path, sep="\t", index=False, compression="gzip")
            tmp_path.replace(out_path)
            return out_path
        except Exception as exc:
            last_err = scrub_secret(f"{type(exc).__name__}: {exc}", api_key)
            backoff = (2 ** attempt) * 2.0 + random.uniform(0.2, 1.0)
            time.sleep(backoff)
            client = make_client(api_key, rpc_timeout_sec=120)

    raise RuntimeError(
        f"Failed human ortholog scoring pair ({request_id}, {condition}) after retries: {last_err}"
    )

def summarize_focal_scores(all_df: pd.DataFrame) -> pd.DataFrame:
    work = all_df.copy()
    work["gene_id_base"] = work["gene_id_base"].fillna("").astype(str)
    target_match = work["gene_id_base"] == work["target_human_gene_id"]
    med28_match = (work["gene_id_base"] == MED28_GENE_ID) & (
        work["candidate_gene"].isin(["LAP3", "LCORL", "NCAPG"])
    )
    center_match = work["gene_id_base"] == ""

    focal = work[target_match | med28_match | center_match].copy()
    focal["focal_target"] = np.where(
        target_match.loc[focal.index],
        focal["candidate_gene"],
        np.where(med28_match.loc[focal.index], "MED28", "variant_center"),
    )

    group_cols = [
        "request_id",
        "candidate_gene",
        "cow_site",
        "human_variant_expected",
        "projection_ref_flip",
        "orthology_evidence",
        "condition",
        "short_label",
        "lineage_group",
        "armB_core6",
        "display_order",
        "focal_target",
        "output_type",
        "variant_scorer",
        "is_signed_scorer",
    ]

    records: list[dict[str, Any]] = []
    for keys, sub in focal.groupby(group_cols, sort=False, dropna=False):
        rec = dict(zip(group_cols, keys))
        vals = sub["raw_score"].astype(float).to_numpy()
        cvals = sub["cattle_signed_raw_score"].astype(float).to_numpy()
        obs_mask = sub["imputation_mode"].astype(str).eq("observed").to_numpy()
        idx_max = int(np.argmax(np.abs(vals)))

        rec["n_tracks"] = int(len(sub))
        rec["n_observed_tracks"] = int(obs_mask.sum())
        rec["mean_raw_score"] = float(np.mean(vals))
        rec["mean_cattle_signed_raw_score"] = float(np.mean(cvals))
        rec["max_abs_raw_score"] = float(np.max(np.abs(vals)))
        rec["signed_at_max_abs_human"] = float(vals[idx_max])
        rec["signed_at_max_abs_cattle"] = float(cvals[idx_max])
        rec["observed_only_mean_cattle_signed"] = (
            float(np.mean(cvals[obs_mask])) if obs_mask.any() else np.nan
        )
        rec["top_track_name"] = str(sub.iloc[idx_max]["track_name"])
        rec["top_imputation_mode"] = str(sub.iloc[idx_max]["imputation_mode"])
        records.append(rec)

    return pd.DataFrame(records)

def build_ag1_comparison(focal_df: pd.DataFrame) -> pd.DataFrame:
    ag1 = pd.read_csv(AG1_SUMMARY_PATH, sep="\t")
    ag1 = ag1[ag1["candidate"].isin(FOCAL_CANDIDATES)].copy()
    ag1["projection_ref_flip_bool"] = ag1["projection_ref_flip"].astype(str).str.lower() == "true"
    ag1["ag1_is_signed"] = ag1["scorer"].astype(str).str.contains("GeneMaskLFCScorer")
    ag1["ag1_cattle_signed_raw"] = np.where(
        ag1["ag1_is_signed"] & ag1["projection_ref_flip_bool"],
        -ag1["raw_score"].astype(float),
        ag1["raw_score"].astype(float),
    )

    ag2_gene = focal_df[focal_df["focal_target"] == focal_df["candidate_gene"]].copy()
    rows: list[dict[str, Any]] = []
    for _, r in ag1.iterrows():
        req_id = str(r["request_id"])
        otype = str(r["output_type"])
        tissue = str(r["tissue"])
        bulk_cond = "UBERON:0001134" if tissue == "skeletal_muscle" else "UBERON:0002107"
        sc_group = "muscle_sc" if tissue == "skeletal_muscle" else "liver_sc"
        scorer_prefix = str(r["scorer"]).split("(")[0]

        sub_req = ag2_gene[(ag2_gene["request_id"] == req_id) & (ag2_gene["output_type"] == otype)]
        if scorer_prefix == "PolyadenylationScorer":
            sub_req = sub_req[sub_req["variant_scorer"].str.contains("PolyadenylationScorer")]
        elif scorer_prefix == "GeneMaskLFCScorer":
            sub_req = sub_req[sub_req["variant_scorer"].str.contains("GeneMaskLFCScorer")]

        bulk_match = sub_req[sub_req["condition"] == bulk_cond]
        sc_match = sub_req[sub_req["lineage_group"] == sc_group]

        sc_expr = ag2_gene[
            (ag2_gene["request_id"] == req_id)
            & (ag2_gene["lineage_group"] == sc_group)
            & (ag2_gene["output_type"] == "SC_GENE_EXPRESSION")
            & (ag2_gene["is_signed_scorer"])
        ]
        sc_atac = focal_df[
            (focal_df["request_id"] == req_id)
            & (focal_df["lineage_group"] == sc_group)
            & (focal_df["output_type"] == "SC_ATAC")
            & (focal_df["is_signed_scorer"])
        ]

        top_sc_label = ""
        top_sc_val = np.nan
        if not sc_match.empty:
            idx = int(np.argmax(np.abs(sc_match["signed_at_max_abs_cattle"].to_numpy())))
            top_sc_label = str(sc_match.iloc[idx]["short_label"])
            top_sc_val = float(sc_match.iloc[idx]["signed_at_max_abs_cattle"])

        top_scexpr_label = ""
        top_scexpr_val = np.nan
        if not sc_expr.empty:
            idx = int(np.argmax(np.abs(sc_expr["signed_at_max_abs_cattle"].to_numpy())))
            top_scexpr_label = str(sc_expr.iloc[idx]["short_label"])
            top_scexpr_val = float(sc_expr.iloc[idx]["signed_at_max_abs_cattle"])

        top_scatac_label = ""
        top_scatac_val = np.nan
        if not sc_atac.empty:
            idx = int(np.argmax(np.abs(sc_atac["signed_at_max_abs_cattle"].to_numpy())))
            top_scatac_label = str(sc_atac.iloc[idx]["short_label"])
            top_scatac_val = float(sc_atac.iloc[idx]["signed_at_max_abs_cattle"])

        rows.append(
            {
                "candidate": str(r["candidate"]),
                "request_id": req_id,
                "cow_sites": str(r["cow_sites"]),
                "human_variant": str(r["human_variant"]),
                "tissue": tissue,
                "output_type": otype,
                "ag1_scorer": str(r["scorer"]),
                "ag1_raw_score": float(r["raw_score"]),
                "ag1_quantile_score": float(r["quantile_score"]),
                "ag1_cattle_signed_raw": float(r["ag1_cattle_signed_raw"]),
                "ag2_bulk_mean_cattle_signed": (
                    float(bulk_match["mean_cattle_signed_raw_score"].mean())
                    if not bulk_match.empty
                    else np.nan
                ),
                "ag2_bulk_max_abs_cattle_signed": (
                    float(bulk_match.iloc[0]["signed_at_max_abs_cattle"])
                    if not bulk_match.empty
                    else np.nan
                ),
                "ag2_sc_same_modality_mean": (
                    float(sc_match["mean_cattle_signed_raw_score"].mean())
                    if not sc_match.empty
                    else np.nan
                ),
                "ag2_sc_same_modality_top_cell": top_sc_label,
                "ag2_sc_same_modality_top_val": top_sc_val,
                "ag2_sc_gene_expr_top_cell": top_scexpr_label,
                "ag2_sc_gene_expr_top_cattle_signed": top_scexpr_val,
                "ag2_sc_atac_top_cell": top_scatac_label,
                "ag2_sc_atac_top_cattle_signed": top_scatac_val,
                "projection_ref_flip": bool(r["projection_ref_flip_bool"]),
            }
        )
    return pd.DataFrame(rows)

def main() -> int:
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    load_dotenv(ENV_PATH, override=False)
    api_key = os.environ.get("ALPHAGENOME_API_KEY", "").strip()
    if not api_key:
        raise RuntimeError(f"ALPHAGENOME_API_KEY missing from env or {ENV_PATH}")

    req_df, cond_df = load_arm_a_tasks()
    scorers, signed_map = select_scorers()
    pairs = [
        (r.to_dict(), c.to_dict())
        for _, r in req_df.iterrows()
        for _, c in cond_df.iterrows()
    ]
    print(
        f"human ortholog scoring: {len(req_df)} requests x {len(cond_df)} conditions = {len(pairs)} pairs; {len(scorers)} scorers",
        flush=True,
    )

    t0 = time.time()
    ckpt_paths: list[Path] = []
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = {
            pool.submit(score_single_pair, api_key, r, c, scorers, signed_map): (
                r["request_id"],
                c["condition"],
            )
            for r, c in pairs
        }
        for i, fut in enumerate(as_completed(futures), start=1):
            req_id, cond = futures[fut]
            path = fut.result()
            ckpt_paths.append(path)
            if i % 15 == 0 or i == len(futures):
                print(
                    f"  Progress {i}/{len(futures)} ({time.time()-t0:.1f}s) latest={req_id}@{cond}",
                    flush=True,
                )

    frames = [pd.read_csv(p, sep="\t", compression="gzip") for p in sorted(ckpt_paths)]
    all_df = pd.concat(frames, ignore_index=True)
    all_out = RESULTS_DIR / "armA_all_cell_scores.tsv.gz"
    all_df.to_csv(all_out, sep="\t", index=False, compression="gzip")

    focal_df = summarize_focal_scores(all_df)
    focal_out = RESULTS_DIR / "armA_focal_gene_cell_scores.tsv"
    focal_df.to_csv(focal_out, sep="\t", index=False)

    comp_df = build_ag1_comparison(focal_df)
    comp_out = RESULTS_DIR / "AG1_bulk_vs_AG2_cell_comparison.tsv"
    comp_df.to_csv(comp_out, sep="\t", index=False)

    print(
        f"human ortholog scoring complete in {time.time()-t0:.1f}s | all_rows={len(all_df)} | focal_rows={len(focal_df)} | ag1_cmp_rows={len(comp_df)}",
        flush=True,
    )
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
