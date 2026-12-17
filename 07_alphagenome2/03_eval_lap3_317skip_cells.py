"""Predict LAP3 exon 8-10 skipping across total and poly(A)+ RNA tracks with AlphaGenome 2."""
from __future__ import annotations

import gzip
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
from alphagenome.models.v2 import dna_client
from dotenv import load_dotenv

ROOT_DIR = Path(r"/path/to/huaxi-molqtl")
BASE_DIR = ROOT_DIR / "outputs" / "alphagenome2"
INPUTS_DIR = BASE_DIR / "inputs"
RESULTS_DIR = BASE_DIR / "results"
CKPT_DIR = RESULTS_DIR / "checkpoints_lap3_317skip"

LOCAL_CHR6_GZ = (
    ROOT_DIR
    / "outputs"
    / "lap3_sequence_analysis"
    / "bosTau9_chr6_37000000_38000000.txt.gz"
)
UCSC_CHR6_CACHE = INPUTS_DIR / "bosTau9_chr6_37130000_37345000.txt"
GENE_COORDS_PATH = INPUTS_DIR / "bovine_gene_coords.tsv"
CONDITIONS_PATH = RESULTS_DIR / "selected_cell_conditions.tsv"
WS3_PATH = (
    ROOT_DIR
    / "outputs"
    / "lap3_nmd"
    / "tables"
    / "ws3_lap3_variant_7omics_attribution.tsv"
)
QC_LMM_PATH = (
    ROOT_DIR
    / "outputs"
    / "lap3_skip_read_lmm"
    / "results"
    / "LAP3_read_model_QC.tsv"
)
GENO_SUM_PATH = (
    ROOT_DIR
    / "outputs"
    / "lap3_skip_read_lmm"
    / "results"
    / "LAP3_genotype_read_summary.tsv"
)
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
ENV_PATH = Path.home() / ".env"

S0_100K = 37095000
LEN_100K = dna_client.SEQUENCE_LENGTH_100KB

S0_16K = 37150000
LEN_16K = dna_client.SEQUENCE_LENGTH_16KB

BOVINE_JUNCTIONS: dict[str, tuple[int, int]] = {
    "skip_E7_E11": (37151070, 37163238),
    "inc_E7_E8": (37151070, 37156735),
    "inc_E8_E9": (37156860, 37158001),
    "inc_E9_E10": (37158090, 37158945),
    "inc_E10_E11": (37159048, 37163238),
    "inc_E11_E12": (37163318, 37165068),
    "skip_E7_E9": (37151070, 37158001),
    "skip_E7_E10": (37151070, 37158945),
    "skip_E8_E11": (37156860, 37163238),
    "skip_E9_E11": (37158090, 37163238),
    "skip_E10_E12": (37159048, 37165068),
}

HUMAN_JUNCTIONS: dict[str, tuple[int, int]] = {
    "skip_E7_E11": (17588977, 17604587),
    "inc_E7_E8": (17588977, 17595409),
    "inc_E8_E9": (17595534, 17597045),
    "inc_E9_E10": (17597134, 17598455),
    "inc_E10_E11": (17598558, 17604587),
    "inc_E11_E12": (17604667, 17606828),
    "skip_E7_E9": (17588977, 17597045),
    "skip_E7_E10": (17588977, 17598455),
    "skip_E8_E11": (17595534, 17604587),
    "skip_E9_E11": (17597134, 17604587),
    "skip_E10_E12": (17598558, 17606828),
}

OBSERVED_SJ_CONDITIONS: list[dict[str, Any]] = [
    {"condition": "CL:0002372", "short_label": "Myotube", "lineage": "myogenic_sc", "display_order": 1},
    {"condition": "CL:0000187", "short_label": "Muscle cell", "lineage": "myogenic_sc", "display_order": 2},
    {"condition": "UBERON:0001134_CL:0000594", "short_label": "SkM satellite (MuSC)", "lineage": "myogenic_sc", "display_order": 3},
    {"condition": "UBERON:0001134_CL:0000515", "short_label": "SkM myoblast", "lineage": "myogenic_sc", "display_order": 4},
    {"condition": "UBERON:0002190_CL:0002570", "short_label": "Adipose MSC (FAP-like)", "lineage": "stromal_immune_sc", "display_order": 5},
    {"condition": "UBERON:0001638_CL:0002543", "short_label": "Vein endothelial", "lineage": "stromal_immune_sc", "display_order": 6},
    {"condition": "UBERON:0000178_CL:0001054", "short_label": "CD14+ monocyte", "lineage": "stromal_immune_sc", "display_order": 7},
    {"condition": "CL:0000182", "short_label": "Primary hepatocyte", "lineage": "hepatic_sc", "display_order": 8},
    {"condition": "UBERON:0008450", "short_label": "Psoas muscle (bulk)", "lineage": "muscle_bulk", "display_order": 9},
    {"condition": "UBERON:0001134", "short_label": "Skeletal muscle (bulk)", "lineage": "muscle_bulk", "display_order": 10},
    {"condition": "UBERON:0002107", "short_label": "Liver (bulk)", "lineage": "liver_bulk", "display_order": 11},
]

TRACK1_SPECS: list[dict[str, Any]] = [
    {"seq_id": "NATIVE_REF", "category": "reference", "pos1": "", "role": "bosTau9 reference", "edits": {}, "display_order": 0},
    {"seq_id": "LAP3_37140287_T_C", "category": "candidate_snv", "pos1": "37140287", "role": "-465 bp promoter (ABC=1.00)", "edits": {37140287: "C"}, "display_order": 1},
    {"seq_id": "LAP3_37151618_A_G", "category": "candidate_snv", "pos1": "37151618", "role": "Orig eQTL lead (I7 +548 bp)", "edits": {37151618: "G"}, "display_order": 2},
    {"seq_id": "LAP3_37159778_G_C", "category": "candidate_snv", "pos1": "37159778", "role": "Joint eQTL/skip lead (I10)", "edits": {37159778: "C"}, "display_order": 3},
    {"seq_id": "LAP3_37159844_G_C", "category": "candidate_snv", "pos1": "37159844", "role": "exonQTL lead (I10, human ortholog)", "edits": {37159844: "C"}, "display_order": 4},
    {"seq_id": "LAP3_37163223_C_G", "category": "candidate_snv", "pos1": "37163223", "role": "E11 -16 bp PPT SNV", "edits": {37163223: "G"}, "display_order": 5},
    {"seq_id": "LAP3_37163224_A_G", "category": "candidate_snv", "pos1": "37163224", "role": "E11 -15 bp PPT SNV", "edits": {37163224: "G"}, "display_order": 6},
    {"seq_id": "LAP3_37163223_24_CA_GG", "category": "candidate_haplotype", "pos1": "37163223,37163224", "role": "E11 -16/-15 bp compound PPT", "edits": {37163223: "G", 37163224: "G"}, "display_order": 7},
    {"seq_id": "LAP3_37166897_G_A", "category": "candidate_snv", "pos1": "37166897", "role": "sQTL_317skip WASP2 anchor", "edits": {37166897: "A"}, "display_order": 8},
    {"seq_id": "LAP3_37168746_C_T", "category": "candidate_snv", "pos1": "37168746", "role": "LAP3 ABC / MED28 CRE", "edits": {37168746: "T"}, "display_order": 9},
    {"seq_id": "LAP3_37183090_G_A", "category": "candidate_snv", "pos1": "37183090", "role": "Orig stQTL lead (+16.9 kb)", "edits": {37183090: "A"}, "display_order": 10},
    {
        "seq_id": "LAP3_FULL_9SNP_ALT_HAP",
        "category": "candidate_haplotype",
        "pos1": "9_SNPs_37140287_to_37183090",
        "role": "Full 9-SNV ALT haplotype",
        "edits": {
            37140287: "C",
            37151618: "G",
            37159778: "C",
            37159844: "C",
            37163223: "G",
            37163224: "G",
            37166897: "A",
            37168746: "T",
            37183090: "A",
        },
        "display_order": 11,
    },
    {"seq_id": "POSCTRL_E8_acc_37156735_G_A", "category": "pos_control", "pos1": "37156735", "role": "PosCtrl: E8 -1 AG->AA", "edits": {37156735: "A"}, "display_order": 12},
    {"seq_id": "POSCTRL_E10_don_37159049_G_A", "category": "pos_control", "pos1": "37159049", "role": "PosCtrl: E10 +1 GT->AT", "edits": {37159049: "A"}, "display_order": 13},
    {
        "seq_id": "POSCTRL_Cassette_3Acc_Ablation",
        "category": "pos_control",
        "pos1": "37156735,37158001,37158945",
        "role": "PosCtrl: E8+E9+E10 AG->AA",
        "edits": {37156735: "A", 37158001: "A", 37158945: "A"},
        "display_order": 14,
    },
]

TRACK2_SPECS: list[dict[str, Any]] = [
    {"seq_id": "NATIVE_REF", "category": "reference", "pos1": "", "role": "bosTau9 reference", "edits": {}},
    {"seq_id": "LAP3_37151618_A_G", "category": "candidate_snv", "pos1": "37151618", "role": "Orig eQTL lead (I7)", "edits": {37151618: "G"}},
    {"seq_id": "LAP3_37159778_G_C", "category": "candidate_snv", "pos1": "37159778", "role": "Joint eQTL/skip lead (I10)", "edits": {37159778: "C"}},
    {"seq_id": "LAP3_37159844_G_C", "category": "candidate_snv", "pos1": "37159844", "role": "exonQTL lead (I10)", "edits": {37159844: "C"}},
    {"seq_id": "LAP3_37163223_C_G", "category": "candidate_snv", "pos1": "37163223", "role": "E11 -16 bp PPT SNV", "edits": {37163223: "G"}},
    {"seq_id": "LAP3_37163224_A_G", "category": "candidate_snv", "pos1": "37163224", "role": "E11 -15 bp PPT SNV", "edits": {37163224: "G"}},
    {"seq_id": "LAP3_37163223_24_CA_GG", "category": "candidate_haplotype", "pos1": "37163223,37163224", "role": "E11 -16/-15 bp CA>GG", "edits": {37163223: "G", 37163224: "G"}},
    {
        "seq_id": "LAP3_INWIN_5SNP_ALT_HAP",
        "category": "candidate_haplotype",
        "pos1": "37151618,37159778,37159844,37163223,37163224",
        "role": "In-window 5-SNV ALT haplotype",
        "edits": {37151618: "G", 37159778: "C", 37159844: "C", 37163223: "G", 37163224: "G"},
    },
    {
        "seq_id": "POSCTRL_Cassette_3Acc_Ablation",
        "category": "pos_control",
        "pos1": "37156735,37158001,37158945",
        "role": "PosCtrl: E8+E9+E10 AG->AA",
        "edits": {37156735: "A", 37158001: "A", 37158945: "A"},
    },
]

TRACK2_OUTPUTS = [
    dna_client.OutputType.RNA_SEQ,
    dna_client.OutputType.SPLICE_SITES,
    dna_client.OutputType.SPLICE_SITE_USAGE,
    dna_client.OutputType.SC_ATAC,
]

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

def apply_edits(base_seq: str, start0: int, edits: dict[int, str]) -> str:
    chars = list(base_seq)
    seq_len = len(chars)
    for pos1, nt in edits.items():
        idx = pos1 - 1 - start0
        if not (0 <= idx < seq_len):
            raise ValueError(f"Edit position chr6:{pos1} outside [{start0}, {start0 + seq_len})")
        chars[idx] = nt
    return "".join(chars)

def load_verified_chr6() -> str:
    chr6_seq = gzip.open(LOCAL_CHR6_GZ, "rt", encoding="utf-8").read().strip().upper()
    assert len(chr6_seq) == 1000000, f"Unexpected chr6 length: {len(chr6_seq)}"

    ucsc_seq = UCSC_CHR6_CACHE.read_text(encoding="utf-8").strip().upper()
    assert len(ucsc_seq) == 215000
    assert ucsc_seq == chr6_seq[37130000 - 37000000 : 37345000 - 37000000], "UCSC vs local chr6 mismatch"

    ws3 = pd.read_csv(WS3_PATH, sep="\t").set_index("pos")
    cands = [37140287, 37151618, 37159778, 37159844, 37163223, 37163224, 37166897, 37168746, 37183090]
    for p in cands:
        b = chr6_seq[p - 37000001]
        assert b == str(ws3.loc[p, "ref"]), f"ws3 ref mismatch at chr6:{p}: bosTau9={b}"

    for acc0 in (37150910, 37156734, 37158000, 37158944, 37163237):
        assert chr6_seq[acc0 - 37000001 : acc0 - 37000001 + 2] == "AG"
    for don1 in (37151071, 37156861, 37158091, 37159049, 37163319):
        assert chr6_seq[don1 - 37000001 : don1 - 37000001 + 2] == "GT"

    print("Verified 100% bosTau9 chr6 sequence, 9 candidate ref alleles, and E7..E11 AG/GT motifs.", flush=True)
    return chr6_seq

def predict_t1_cached(api_key: str, seq_id: str, sequence: str, condition: str) -> Path:
    csafe = safe_filename(condition)
    out_npz = CKPT_DIR / f"t1_{seq_id}__{csafe}.npz"
    meta_json = CKPT_DIR / f"t1_meta__{csafe}.json"
    if out_npz.exists() and out_npz.stat().st_size > 200 and meta_json.exists():
        return out_npz

    client = make_client(api_key, rpc_timeout_sec=120)
    last_err = ""
    for attempt in range(4):
        try:
            out = client.predict_sequence(
                sequence=sequence,
                organism=dna_client.Organism.HOMO_SAPIENS,
                requested_outputs=[dna_client.OutputType.SPLICE_JUNCTIONS],
                condition=condition,
            )
            sj = out.splice_junctions
            starts0 = np.array([S0_100K + int(j.start) for j in sj.junctions], dtype=np.int64)
            ends0 = np.array([S0_100K + int(j.end) for j in sj.junctions], dtype=np.int64)
            strands = np.array([str(j.strand) for j in sj.junctions], dtype="U2")
            values = np.asarray(sj.values, dtype=np.float32)

            if not meta_json.exists():
                m = sj.metadata
                meta_payload = {
                    "name": m["name"].astype(str).tolist() if "name" in m else [],
                    "assay": m["Assay title"].astype(str).tolist() if "Assay title" in m else [],
                    "data_source": m["data_source"].astype(str).tolist() if "data_source" in m else [],
                }
                meta_json.write_text(json.dumps(meta_payload, indent=2), encoding="utf-8")

            tmp = out_npz.with_suffix(".tmp.npz")
            np.savez_compressed(tmp, starts0=starts0, ends0=ends0, strands=strands, values=values)
            tmp.replace(out_npz)
            return out_npz
        except Exception as exc:
            last_err = scrub_secret(f"{type(exc).__name__}: {exc}", api_key)
            time.sleep((2 ** attempt) * 2.0 + random.uniform(0.2, 0.8))
            client = make_client(api_key, rpc_timeout_sec=120)

    raise RuntimeError(f"Failed T1 ({seq_id}, {condition}): {last_err}")

def predict_t2_cached(api_key: str, seq_id: str, sequence: str, condition: str) -> Path:
    csafe = safe_filename(condition)
    out_npz = CKPT_DIR / f"t2_{seq_id}__{csafe}.npz"
    meta_json = CKPT_DIR / f"t2_meta__{csafe}.json"
    if out_npz.exists() and out_npz.stat().st_size > 1000 and meta_json.exists():
        return out_npz

    client = make_client(api_key, rpc_timeout_sec=120)
    last_err = ""
    for attempt in range(4):
        try:
            out = client.predict_sequence(
                sequence=sequence,
                organism=dna_client.Organism.HOMO_SAPIENS,
                requested_outputs=TRACK2_OUTPUTS,
                condition=condition,
            )
            arrays: dict[str, np.ndarray] = {}
            meta_dict: dict[str, Any] = {}
            for ot in TRACK2_OUTPUTS:
                field = ot.name.lower()
                td = getattr(out, field)
                arrays[field] = td.values.astype(np.float32)
                m = td.metadata
                meta_dict[field] = {
                    "name": m["name"].astype(str).tolist() if "name" in m else [],
                    "strand": m["strand"].astype(str).tolist() if "strand" in m else [],
                }
            if not meta_json.exists():
                meta_json.write_text(json.dumps(meta_dict, indent=2), encoding="utf-8")

            tmp = out_npz.with_suffix(".tmp.npz")
            np.savez_compressed(tmp, **arrays)
            tmp.replace(out_npz)
            return out_npz
        except Exception as exc:
            last_err = scrub_secret(f"{type(exc).__name__}: {exc}", api_key)
            time.sleep((2 ** attempt) * 2.5 + random.uniform(0.2, 1.0))
            client = make_client(api_key, rpc_timeout_sec=120)

    raise RuntimeError(f"Failed T2 ({seq_id}, {condition}): {last_err}")

def predict_t3_hg38_cached(api_key: str, iv: genome.Interval, var: genome.Variant, condition: str) -> Path:
    csafe = safe_filename(condition)
    out_npz = CKPT_DIR / f"t3_hg38__{csafe}.npz"
    meta_json = CKPT_DIR / f"t3_meta__{csafe}.json"
    if out_npz.exists() and out_npz.stat().st_size > 500 and meta_json.exists():
        return out_npz

    client = make_client(api_key, rpc_timeout_sec=120)
    last_err = ""
    for attempt in range(4):
        try:
            vo = client.predict_variant(
                interval=iv,
                variant=var,
                organism=dna_client.Organism.HOMO_SAPIENS,
                requested_outputs=[dna_client.OutputType.SPLICE_JUNCTIONS],
                condition=condition,
            )
            rsj = vo.reference.splice_junctions
            asj = vo.alternate.splice_junctions
            if not meta_json.exists():
                m = rsj.metadata
                meta_json.write_text(
                    json.dumps(
                        {
                            "name": m["name"].astype(str).tolist() if "name" in m else [],
                            "data_source": m["data_source"].astype(str).tolist() if "data_source" in m else [],
                        },
                        indent=2,
                    ),
                    encoding="utf-8",
                )
            tmp = out_npz.with_suffix(".tmp.npz")
            np.savez_compressed(
                tmp,
                ref_starts0=np.array([int(j.start) for j in rsj.junctions], dtype=np.int64),
                ref_ends0=np.array([int(j.end) for j in rsj.junctions], dtype=np.int64),
                ref_strands=np.array([str(j.strand) for j in rsj.junctions], dtype="U2"),
                ref_values=np.asarray(rsj.values, dtype=np.float32),
                alt_starts0=np.array([int(j.start) for j in asj.junctions], dtype=np.int64),
                alt_ends0=np.array([int(j.end) for j in asj.junctions], dtype=np.int64),
                alt_strands=np.array([str(j.strand) for j in asj.junctions], dtype="U2"),
                alt_values=np.asarray(asj.values, dtype=np.float32),
            )
            tmp.replace(out_npz)
            return out_npz
        except Exception as exc:
            last_err = scrub_secret(f"{type(exc).__name__}: {exc}", api_key)
            time.sleep((2 ** attempt) * 2.0 + random.uniform(0.2, 0.8))
            client = make_client(api_key, rpc_timeout_sec=120)

    raise RuntimeError(f"Failed T3 hg38 ({condition}): {last_err}")

def assay_indices(names: list[str], data_sources: list[str] | None = None) -> tuple[int, int, int]:
    idx_pa_enc = next((i for i, n in enumerate(names) if "polya" in n.lower() and "encode" in n.lower()), 0)
    idx_pa_gtex = next((i for i, n in enumerate(names) if "polya" in n.lower() and "gtex" in n.lower()), 1)
    idx_tot_enc = next((i for i, n in enumerate(names) if "total" in n.lower() and "encode" in n.lower()), 2)
    return idx_pa_enc, idx_pa_gtex, idx_tot_enc

def compute_junction_metrics(
    jmap: dict[tuple[int, int], np.ndarray],
    junc_defs: dict[str, tuple[int, int]],
    idx_pa_enc: int,
    idx_pa_gtex: int,
    idx_tot_enc: int,
) -> dict[str, float]:
    res: dict[str, float] = {}
    for jname, coord in junc_defs.items():
        vals = jmap.get(coord, np.zeros(3, dtype=float))
        res[f"{jname}_pa_enc"] = float(vals[idx_pa_enc])
        res[f"{jname}_pa_gtex"] = float(vals[idx_pa_gtex])
        res[f"{jname}_tot_enc"] = float(vals[idx_tot_enc])
        res[f"{jname}_mean"] = float(vals.mean())
        res[f"{jname}_polya_mean"] = float(0.5 * (vals[idx_pa_enc] + vals[idx_pa_gtex]))

    for suf in ("mean", "pa_enc", "pa_gtex", "tot_enc", "polya_mean"):
        sk = res[f"skip_E7_E11_{suf}"]
        e78 = res[f"inc_E7_E8_{suf}"]
        e1011 = res[f"inc_E10_E11_{suf}"]
        e1112 = res[f"inc_E11_E12_{suf}"]
        e1012 = res[f"skip_E10_E12_{suf}"]
        inc_flk = 0.5 * (e78 + e1011)
        res[f"inc_flank_{suf}"] = inc_flk
        res[f"cluster_skip_317_pct_{suf}"] = 100.0 * sk / (sk + e78 + e1011 + 1e-12)
        res[f"psi_skip_317_pct_{suf}"] = 100.0 * sk / (sk + inc_flk + 1e-12)
        res[f"shared_E7_donor_skip_pct_{suf}"] = 100.0 * sk / (sk + e78 + 1e-12)
        res[f"psi_skip_E11_single_pct_{suf}"] = 100.0 * e1012 / (e1012 + 0.5 * (e1011 + e1112) + 1e-12)

    return res

def extract_track1(seqs_100k: dict[str, str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows: list[dict[str, Any]] = []
    arc_rows: list[dict[str, Any]] = []

    for c in OBSERVED_SJ_CONDITIONS:
        cond = c["condition"]
        csafe = safe_filename(cond)
        meta = json.loads((CKPT_DIR / f"t1_meta__{csafe}.json").read_text(encoding="utf-8"))
        idx_pa_enc, idx_pa_gtex, idx_tot_enc = assay_indices(meta.get("name", []), meta.get("data_source", []))

        ref_data = np.load(CKPT_DIR / f"t1_NATIVE_REF__{csafe}.npz")
        ref_jmap: dict[tuple[int, int], np.ndarray] = {}
        for gs, ge, st, vals in zip(ref_data["starts0"], ref_data["ends0"], ref_data["strands"], ref_data["values"]):
            if st == "+":
                ref_jmap[(int(gs), int(ge))] = np.asarray(vals, dtype=float)
                if 37140000 <= int(gs) <= 37166500 and 37140000 <= int(ge) <= 37166500:
                    arc_rows.append(
                        {
                            "condition": cond,
                            "short_label": c["short_label"],
                            "lineage": c["lineage"],
                            "display_order": c["display_order"],
                            "start0": int(gs),
                            "end0": int(ge),
                            "span_bp": int(ge) - int(gs),
                            "pa_encode": float(vals[idx_pa_enc]),
                            "pa_gtex": float(vals[idx_pa_gtex]),
                            "tot_encode": float(vals[idx_tot_enc]),
                            "mean_val": float(np.mean(vals)),
                            "polya_mean": float(0.5 * (vals[idx_pa_enc] + vals[idx_pa_gtex])),
                            "is_317_skip": (int(gs) == 37151070 and int(ge) == 37163238),
                        }
                    )

        ref_m = compute_junction_metrics(ref_jmap, BOVINE_JUNCTIONS, idx_pa_enc, idx_pa_gtex, idx_tot_enc)

        for spec in TRACK1_SPECS:
            sid = spec["seq_id"]
            d = np.load(CKPT_DIR / f"t1_{sid}__{csafe}.npz")
            jm: dict[tuple[int, int], np.ndarray] = {}
            for gs, ge, st, vals in zip(d["starts0"], d["ends0"], d["strands"], d["values"]):
                if st == "+":
                    jm[(int(gs), int(ge))] = np.asarray(vals, dtype=float)
            m = compute_junction_metrics(jm, BOVINE_JUNCTIONS, idx_pa_enc, idx_pa_gtex, idx_tot_enc)

            row: dict[str, Any] = {
                "seq_id": sid,
                "category": spec["category"],
                "pos1": spec["pos1"],
                "role": spec["role"],
                "seq_display_order": spec["display_order"],
                "condition": cond,
                "short_label": c["short_label"],
                "lineage": c["lineage"],
                "cond_display_order": c["display_order"],
                "n_total_junctions": int(len(d["starts0"])),
                "dPSI_317_pct_mean": m["psi_skip_317_pct_mean"] - ref_m["psi_skip_317_pct_mean"],
                "dPSI_317_pct_polya": m["psi_skip_317_pct_polya_mean"] - ref_m["psi_skip_317_pct_polya_mean"],
                "dPSI_317_pct_tot": m["psi_skip_317_pct_tot_enc"] - ref_m["psi_skip_317_pct_tot_enc"],
                "log2FC_psi_317_mean": float(np.log2((m["psi_skip_317_pct_mean"] + 1e-9) / (ref_m["psi_skip_317_pct_mean"] + 1e-9))),
                "log2FC_psi_317_tot": float(np.log2((m["psi_skip_317_pct_tot_enc"] + 1e-9) / (ref_m["psi_skip_317_pct_tot_enc"] + 1e-9))),
                "d_skip_E7_E11_mean": m["skip_E7_E11_mean"] - ref_m["skip_E7_E11_mean"],
                "d_inc_flank_lfc_mean": float(np.log2((m["inc_flank_mean"] + 1e-6) / (ref_m["inc_flank_mean"] + 1e-6))),
                "d_inc_E7_E8_lfc": float(np.log2((m["inc_E7_E8_mean"] + 1e-6) / (ref_m["inc_E7_E8_mean"] + 1e-6))),
                "d_inc_E10_E11_lfc": float(np.log2((m["inc_E10_E11_mean"] + 1e-6) / (ref_m["inc_E10_E11_mean"] + 1e-6))),
                "dPSI_E11_single_pct_mean": m["psi_skip_E11_single_pct_mean"] - ref_m["psi_skip_E11_single_pct_mean"],
                "tot_vs_polya_psi317_ratio": float((m["psi_skip_317_pct_tot_enc"] + 1e-9) / (m["psi_skip_317_pct_polya_mean"] + 1e-9)),
                "ref_psi_skip_317_pct_mean": ref_m["psi_skip_317_pct_mean"],
                "ref_inc_flank_mean": ref_m["inc_flank_mean"],
            }
            row.update(m)
            rows.append(row)

    df = pd.DataFrame(rows)
    df_arcs = pd.DataFrame(arc_rows)
    return df, df_arcs

def extract_track2(core_conds: pd.DataFrame, gene_coords: pd.DataFrame) -> pd.DataFrame:
    lap3_exons = gene_coords[(gene_coords["gene_name"] == "LAP3") & (gene_coords["feature"] == "exon")].sort_values("start1").reset_index(drop=True)
    def mask_exons(nums: list[int]) -> np.ndarray:
        mask = np.zeros(LEN_16K, dtype=bool)
        for n in nums:
            r = lap3_exons.iloc[n - 1]
            s0 = max(S0_16K, int(r["start1"]) - 1)
            e0 = min(S0_16K + LEN_16K, int(r["end1"]))
            if e0 > s0:
                mask[s0 - S0_16K : e0 - S0_16K] = True
        return mask

    m_cas317 = mask_exons([8, 9, 10])
    m_flank = mask_exons([7, 11, 12])
    m_e7 = mask_exons([7])
    m_e8 = mask_exons([8])
    m_e9 = mask_exons([9])
    m_e10 = mask_exons([10])
    m_e11 = mask_exons([11])
    m_e12 = mask_exons([12])

    assert m_cas317.sum() == 317, f"Expected 317 bp cassette, got {m_cas317.sum()}"
    assert m_flank.sum() == 349, f"Expected 349 bp flank, got {m_flank.sum()}"

    rows: list[dict[str, Any]] = []
    for _, c in core_conds.iterrows():
        cond = str(c["condition"])
        csafe = safe_filename(cond)
        meta = json.loads((CKPT_DIR / f"t2_meta__{csafe}.json").read_text(encoding="utf-8"))

        rna_strands = np.array(meta["rna_seq"]["strand"])
        rna_plus = np.where((rna_strands == "+") | (rna_strands == "."))[0]
        if len(rna_plus) == 0:
            rna_plus = np.arange(len(rna_strands))

        ss_names = meta["splice_sites"]["name"]
        ss_strands = meta["splice_sites"]["strand"]
        don_col = [i for i, (n, st) in enumerate(zip(ss_names, ss_strands)) if "donor" in n and st == "+"][0]
        acc_col = [i for i, (n, st) in enumerate(zip(ss_names, ss_strands)) if "acceptor" in n and st == "+"][0]
        su_strands = np.array(meta["splice_site_usage"]["strand"])
        su_plus = np.where(su_strands == "+")[0]

        def summarize_one(sid: str) -> dict[str, float]:
            npz = np.load(CKPT_DIR / f"t2_{sid}__{csafe}.npz")
            rna = npz["rna_seq"][:, rna_plus].mean(axis=1)
            ss = npz["splice_sites"]
            su = npz["splice_site_usage"][:, su_plus].mean(axis=1)
            sc = npz["sc_atac"].mean(axis=1)

            cas = float(rna[m_cas317].mean())
            flk = float(rna[m_flank].mean())
            ratio = (cas + 1e-5) / (flk + 1e-5)

            def site_peak(arr: np.ndarray, pos1: int) -> float:
                i = pos1 - 1 - S0_16K
                return float(arr[max(0, i - 2) : min(LEN_16K, i + 3)].max())

            return {
                "cas317_rna": cas,
                "flank_rna": flk,
                "e7_rna": float(rna[m_e7].mean()),
                "e8_rna": float(rna[m_e8].mean()),
                "e9_rna": float(rna[m_e9].mean()),
                "e10_rna": float(rna[m_e10].mean()),
                "e11_rna": float(rna[m_e11].mean()),
                "e12_rna": float(rna[m_e12].mean()),
                "cas317_to_flank_ratio": float(ratio),
                "implied_skip_index": float(1.0 - ratio),
                "ss_e7_donor": site_peak(ss[:, don_col], 37151070),
                "ss_e8_acc": site_peak(ss[:, acc_col], 37156736),
                "ss_e9_acc": site_peak(ss[:, acc_col], 37158002),
                "ss_e10_acc": site_peak(ss[:, acc_col], 37158946),
                "ss_e11_acc": site_peak(ss[:, acc_col], 37163239),
                "ssu_e7_donor": site_peak(su, 37151070),
                "ssu_e8_acc": site_peak(su, 37156736),
                "ssu_e9_acc": site_peak(su, 37158002),
                "ssu_e10_acc": site_peak(su, 37158946),
                "ssu_e11_acc": site_peak(su, 37163239),
                "sc_atac_window_mean": float(sc.mean()),
            }

        ref_m = summarize_one("NATIVE_REF")
        for spec in TRACK2_SPECS:
            m = summarize_one(spec["seq_id"])
            row: dict[str, Any] = {
                "seq_id": spec["seq_id"],
                "category": spec["category"],
                "pos1": spec["pos1"],
                "role": spec["role"],
                "condition": cond,
                "short_label": str(c["short_label"]),
                "display_order": int(c["display_order"]),
                "delta_cas317_ratio": m["cas317_to_flank_ratio"] - ref_m["cas317_to_flank_ratio"],
                "log2FC_cas317_rel_flank": float(np.log2(m["cas317_to_flank_ratio"] / ref_m["cas317_to_flank_ratio"])),
                "log2FC_flank_rna": float(np.log2((m["flank_rna"] + 1e-5) / (ref_m["flank_rna"] + 1e-5))),
                "log2FC_cas317_rna": float(np.log2((m["cas317_rna"] + 1e-5) / (ref_m["cas317_rna"] + 1e-5))),
                "d_ss_e8_acc": m["ss_e8_acc"] - ref_m["ss_e8_acc"],
                "d_ss_e9_acc": m["ss_e9_acc"] - ref_m["ss_e9_acc"],
                "d_ss_e10_acc": m["ss_e10_acc"] - ref_m["ss_e10_acc"],
                "d_ss_e11_acc": m["ss_e11_acc"] - ref_m["ss_e11_acc"],
                "d_ssu_e8_acc": m["ssu_e8_acc"] - ref_m["ssu_e8_acc"],
                "d_ssu_e11_acc": m["ssu_e11_acc"] - ref_m["ssu_e11_acc"],
            }
            row.update(m)
            rows.append(row)

    return pd.DataFrame(rows)

def extract_track3(ref_flip: bool) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for c in OBSERVED_SJ_CONDITIONS:
        cond = c["condition"]
        csafe = safe_filename(cond)
        meta = json.loads((CKPT_DIR / f"t3_meta__{csafe}.json").read_text(encoding="utf-8"))
        idx_pa_enc, idx_pa_gtex, idx_tot_enc = assay_indices(meta.get("name", []), meta.get("data_source", []))
        d = np.load(CKPT_DIR / f"t3_hg38__{csafe}.npz")

        def build_jmap(prefix: str) -> dict[tuple[int, int], np.ndarray]:
            jm: dict[tuple[int, int], np.ndarray] = {}
            for gs, ge, st, vals in zip(d[f"{prefix}_starts0"], d[f"{prefix}_ends0"], d[f"{prefix}_strands"], d[f"{prefix}_values"]):
                if st == "+":
                    jm[(int(gs), int(ge))] = np.asarray(vals, dtype=float)
            return jm

        jm_ref = build_jmap("ref")
        jm_alt = build_jmap("alt")
        m_ref = compute_junction_metrics(jm_ref, HUMAN_JUNCTIONS, idx_pa_enc, idx_pa_gtex, idx_tot_enc)
        m_alt = compute_junction_metrics(jm_alt, HUMAN_JUNCTIONS, idx_pa_enc, idx_pa_gtex, idx_tot_enc)

        cattle_alt_m = m_ref if ref_flip else m_alt
        cattle_ref_m = m_alt if ref_flip else m_ref

        rows.append(
            {
                "condition": cond,
                "short_label": c["short_label"],
                "lineage": c["lineage"],
                "display_order": c["display_order"],
                "projection_ref_flip": bool(ref_flip),
                "cattle_ref_psi_skip_317_pct_mean": cattle_ref_m["psi_skip_317_pct_mean"],
                "cattle_alt_psi_skip_317_pct_mean": cattle_alt_m["psi_skip_317_pct_mean"],
                "cattle_alt_minus_ref_dPSI_317_pct_mean": cattle_alt_m["psi_skip_317_pct_mean"] - cattle_ref_m["psi_skip_317_pct_mean"],
                "cattle_alt_minus_ref_log2FC_psi_317": float(
                    np.log2((cattle_alt_m["psi_skip_317_pct_mean"] + 1e-9) / (cattle_ref_m["psi_skip_317_pct_mean"] + 1e-9))
                ),
                "cattle_ref_psi_317_polya_pct": cattle_ref_m["psi_skip_317_pct_polya_mean"],
                "cattle_ref_psi_317_tot_pct": cattle_ref_m["psi_skip_317_pct_tot_enc"],
                "cattle_ref_skip_E7_E11_mean": cattle_ref_m["skip_E7_E11_mean"],
                "cattle_alt_skip_E7_E11_mean": cattle_alt_m["skip_E7_E11_mean"],
                "cattle_ref_inc_flank_mean": cattle_ref_m["inc_flank_mean"],
                "cattle_alt_inc_flank_mean": cattle_alt_m["inc_flank_mean"],
                "cattle_alt_minus_ref_inc_flank_lfc": float(
                    np.log2((cattle_alt_m["inc_flank_mean"] + 1e-6) / (cattle_ref_m["inc_flank_mean"] + 1e-6))
                ),
            }
        )
    return pd.DataFrame(rows)

def main() -> None:
    load_dotenv(ENV_PATH)
    api_key = os.environ.get("ALPHAGENOME_API_KEY", "").strip()
    if not api_key:
        raise RuntimeError(f"ALPHAGENOME_API_KEY missing in {ENV_PATH}")

    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    chr6_seq = load_verified_chr6()

    req_df = pd.read_csv(REQUESTS_PATH, sep="\t")
    elig_df = pd.read_csv(ELIGIBILITY_PATH, sep="\t")
    lap3_req = req_df[req_df["request_id"] == "chr4_17599925_C_G_17075636"].iloc[0]
    lap3_elig = elig_df[(elig_df["gene"] == "LAP3") & (elig_df["cow_site"] == "chr6:37159844")].iloc[0]
    ref_flip = str(lap3_elig["projection_ref_flip"]).lower() == "true"
    assert ref_flip is True, "Expected projection_ref_flip=True for chr4:17599925:C>G"
    hg38_iv = genome.Interval(str(lap3_req["chromosome"]), int(lap3_req["start0"]), int(lap3_req["end0"]))
    hg38_var = genome.Variant(
        str(lap3_req["chromosome"]),
        int(lap3_req["position1"]),
        str(lap3_req["reference"]),
        str(lap3_req["alternate"]),
    )
    print(f"Verified hg38 ortholog request: {hg38_var} in {hg38_iv} (projection_ref_flip={ref_flip})", flush=True)

    base_100k = chr6_seq[S0_100K - 37000000 : S0_100K + LEN_100K - 37000000]
    assert len(base_100k) == LEN_100K
    seqs_100k = {s["seq_id"]: apply_edits(base_100k, S0_100K, s["edits"]) for s in TRACK1_SPECS}

    base_16k = chr6_seq[S0_16K - 37000000 : S0_16K + LEN_16K - 37000000]
    assert len(base_16k) == LEN_16K
    seqs_16k = {s["seq_id"]: apply_edits(base_16k, S0_16K, s["edits"]) for s in TRACK2_SPECS}

    t0 = time.time()
    print("=== Running Track 1: 15 native 100 KB bosTau9 seqs x 11 observed-SJ conditions (165 calls) ===", flush=True)
    jobs_t1 = [(s["seq_id"], seqs_100k[s["seq_id"]], c["condition"]) for s in TRACK1_SPECS for c in OBSERVED_SJ_CONDITIONS]
    done = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = {pool.submit(predict_t1_cached, api_key, sid, seq, cond): (sid, cond) for sid, seq, cond in jobs_t1}
        for fut in as_completed(futs):
            fut.result()
            done += 1
            if done % 33 == 0 or done == len(jobs_t1):
                print(f"  Track 1 progress: {done}/{len(jobs_t1)} ({time.time() - t0:.1f}s)", flush=True)

    cond_df = pd.read_csv(CONDITIONS_PATH, sep="\t")
    core_conds = cond_df[cond_df["armB_core6"].astype(str).str.lower() == "true"].sort_values("display_order")
    assert len(core_conds) == 6
    print("=== Running Track 2: 9 native 16 KB E7-E13 seqs x 6 droplet SC conditions (54 calls) ===", flush=True)
    t1 = time.time()
    jobs_t2 = [(s["seq_id"], seqs_16k[s["seq_id"]], str(c["condition"])) for s in TRACK2_SPECS for _, c in core_conds.iterrows()]
    done = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = {pool.submit(predict_t2_cached, api_key, sid, seq, cond): (sid, cond) for sid, seq, cond in jobs_t2}
        for fut in as_completed(futs):
            fut.result()
            done += 1
            if done % 18 == 0 or done == len(jobs_t2):
                print(f"  Track 2 progress: {done}/{len(jobs_t2)} ({time.time() - t1:.1f}s)", flush=True)

    print("=== Running Track 3: 1 Mb hg38 LAP3 chr4:17599925 C>G x 11 observed-SJ conditions (11 calls) ===", flush=True)
    t2 = time.time()
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = {pool.submit(predict_t3_hg38_cached, api_key, hg38_iv, hg38_var, c["condition"]): c["condition"] for c in OBSERVED_SJ_CONDITIONS}
        for fut in as_completed(futs):
            fut.result()
    print(f"  Track 3 finished ({time.time() - t2:.1f}s)", flush=True)

    gene_coords = pd.read_csv(GENE_COORDS_PATH, sep="\t")
    df_t1, df_arcs = extract_track1(seqs_100k)
    df_t2 = extract_track2(core_conds, gene_coords)
    df_t3 = extract_track3(ref_flip)

    p1 = RESULTS_DIR / "lap3_317skip_100kb_junctions.tsv"
    p_arcs = RESULTS_DIR / "lap3_317skip_100kb_all_lap3_arcs.tsv"
    p2 = RESULTS_DIR / "lap3_317skip_16kb_droplet_sc.tsv"
    p3 = RESULTS_DIR / "lap3_317skip_hg38_ortholog.tsv"
    df_t1.to_csv(p1, sep="\t", index=False)
    df_arcs.to_csv(p_arcs, sep="\t", index=False)
    df_t2.to_csv(p2, sep="\t", index=False)
    df_t3.to_csv(p3, sep="\t", index=False)

    assert len(df_t1) == 15 * 11, f"Expected 165 Track 1 rows, got {len(df_t1)}"
    assert df_t1["psi_skip_317_pct_mean"].notna().all(), "NaN found in psi_skip_317_pct_mean"
    assert len(df_t2) == 9 * 6, f"Expected 54 Track 2 rows, got {len(df_t2)}"
    assert len(df_t3) == 11, f"Expected 11 Track 3 rows, got {len(df_t3)}"

    pc = df_t1[df_t1["seq_id"] == "POSCTRL_Cassette_3Acc_Ablation"]
    print("\n=== Positive control check (POSCTRL_Cassette_3Acc_Ablation vs NATIVE_REF) ===", flush=True)
    print(
        pc[
            [
                "short_label",
                "inc_E7_E8_mean",
                "inc_E9_E10_mean",
                "ref_psi_skip_317_pct_mean",
                "psi_skip_317_pct_mean",
                "dPSI_317_pct_mean",
                "log2FC_psi_317_mean",
            ]
        ].to_string(index=False),
        flush=True,
    )
    assert (pc["inc_E7_E8_mean"] == 0.0).all(), "Positive control did not abolish E7->E8!"
    assert (pc["inc_E9_E10_mean"] == 0.0).all(), "Positive control did not abolish E9->E10!"
    assert (pc["log2FC_psi_317_mean"] > 3.0).all(), "Positive control did not boost E7->E11 >=8x!"

    pc2 = df_t2[df_t2["seq_id"] == "POSCTRL_Cassette_3Acc_Ablation"]
    assert (pc2["log2FC_cas317_rel_flank"] < -0.40).all(), "Track 2 positive control did not deplete 317-bp cassette!"

    qc_emp = pd.read_csv(QC_LMM_PATH, sep="\t")
    geno_emp = pd.read_csv(GENO_SUM_PATH, sep="\t")
    summary = {
        "n_track1_rows": int(len(df_t1)),
        "n_track2_rows": int(len(df_t2)),
        "n_track3_rows": int(len(df_t3)),
        "baseline_100kb_mean_psi317": df_t1[df_t1["seq_id"] == "NATIVE_REF"][
            ["short_label", "psi_skip_317_pct_mean", "psi_skip_317_pct_polya_mean", "psi_skip_317_pct_tot_enc", "inc_flank_mean", "skip_E7_E11_mean"]
        ].to_dict(orient="records"),
        "candidate_max_abs_dPSI_317_pct": float(df_t1[df_t1["category"].isin(["candidate_snv", "candidate_haplotype"])]["dPSI_317_pct_mean"].abs().max()),
        "candidate_max_abs_log2FC_psi317": float(df_t1[df_t1["category"].isin(["candidate_snv", "candidate_haplotype"])]["log2FC_psi_317_mean"].abs().max()),
        "posctrl_3acc_min_log2FC_psi_317": float(pc["log2FC_psi_317_mean"].min()),
        "posctrl_3acc_max_log2FC_psi_317": float(pc["log2FC_psi_317_mean"].max()),
        "posctrl_3acc_track2_min_lfc_cas_rel_flk": float(pc2["log2FC_cas317_rel_flank"].min()),
        "empirical_huaxi_qc": qc_emp.to_dict(orient="records"),
        "empirical_huaxi_dosage_37166897": geno_emp[geno_emp["variant_id"] == "chr6:37166897"].to_dict(orient="records"),
    }
    (RESULTS_DIR / "lap3_317skip_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved all Track 1-3 tables and verified summary JSON in {RESULTS_DIR}", flush=True)

if __name__ == "__main__":
    main()
