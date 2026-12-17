"""Predict SMDT1 alternative 5' splice-site usage and neighbor effects with AlphaGenome 2."""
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
from alphagenome.models.v2 import dna_client
from dotenv import load_dotenv

ROOT_DIR = Path(r"/path/to/huaxi-molqtl")
BASE_DIR = ROOT_DIR / "outputs" / "alphagenome2"
INPUTS_DIR = BASE_DIR / "inputs"
RESULTS_DIR = BASE_DIR / "results"
CKPT_DIR = RESULTS_DIR / "checkpoints_smdt1_chain"

LOCAL_CHR5_FA = (
    ROOT_DIR
    / "outputs"
    / "smdt1_spliceai"
    / "region_chr5_112940001_113140000.fa"
)
UCSC_CHR5_CACHE = INPUTS_DIR / "bosTau9_chr5_113025000_113055000.txt"
HAP_POS_PATH = ROOT_DIR / "outputs" / "smdt1_panels" / "data" / "haplotype_positions.tsv"
EXON_COORDS_PATH = ROOT_DIR / "outputs" / "smdt1_panels" / "data" / "window_genes_exons.tsv"
CONDITIONS_PATH = RESULTS_DIR / "selected_cell_conditions.tsv"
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
ARMA_CKPT_DIR = RESULTS_DIR / "checkpoints_armA"
LAP3_SUMMARY_PATH = RESULTS_DIR / "lap3_317skip_summary.json"
WASP2_SS_JSON = ROOT_DIR / "outputs" / "smdt1_allelic_splicing" / "ALLELIC_SPLICING_RESULT_A_wasp2_ss.json"
MEDIATION_PATH = ROOT_DIR / "outputs" / "smdt1_ndufa6_mediation" / "results" / "mediation_results.tsv"
TRANS_PATH = ROOT_DIR / "outputs" / "smdt1_trans_mediation" / "results" / "lead_vs_controls_summary.tsv"
SKIP_SCAN_PATH = ROOT_DIR / "outputs" / "smdt1_skip_scan" / "results" / "SMDT1_vs_control_junctions.tsv"
ENV_PATH = Path.home() / ".env"

FA_START1 = 112940001
FA_LEN = 200000

S0_100K = 112977000
LEN_100K = dna_client.SEQUENCE_LENGTH_100KB

S0_2A = 113034000
LEN_16K = dna_client.SEQUENCE_LENGTH_16KB

S0_2B = 113040750

BOVINE_SMDT1_JUNCTIONS: dict[str, tuple[int, int, str]] = {
    "j_71nt": (113041132, 113042974, "+"),
    "j_can_E1E2": (113041203, 113042974, "+"),
    "j_can_E2E3": (113043115, 113044428, "+"),
    "j_skip_E1E3": (113041203, 113044428, "+"),
    "j_crypt_113040878": (113040878, 113042974, "+"),
    "j_crypt_113041050": (113041050, 113042974, "+"),
    "j_crypt_113041154": (113041154, 113042974, "+"),
}

NEIGHBOR_CANON_JUNCTIONS: dict[str, list[tuple[int, int, str]]] = {
    "NDUFA6": [
        (113045993, 113046688, "-"),
        (113046804, 113056635, "-"),
    ],
    "PHETA2": [
        (113035731, 113037194, "+"),
        (113037278, 113038295, "+"),
    ],
    "NAGA": [
        (113025232, 113025652, "-"),
        (113025796, 113026921, "-"),
        (113027119, 113028618, "-"),
        (113028780, 113029520, "-"),
        (113029615, 113029924, "-"),
        (113030102, 113030552, "-"),
        (113030724, 113031224, "-"),
        (113031360, 113032152, "-"),
        (113032267, 113032697, "-"),
    ],
}

HUMAN_SMDT1_JUNCTIONS: dict[str, tuple[int, int, str]] = {
    "j_alt49": (42079905, 42081924, "+"),
    "j_can_E1E2": (42079954, 42081924, "+"),
    "j_crypt_42080114": (42080114, 42081924, "+"),
    "j_crypt_42080128": (42080128, 42081924, "+"),
    "j_crypt_42080535": (42080535, 42081924, "+"),
    "j_can_E2E3": (42082065, 42083118, "+"),
    "j_alt_E2E3_42084069": (42082065, 42084069, "+"),
    "j_skip_alt49_E3": (42079905, 42083118, "+"),
    "j_skip_can_E1E3": (42079954, 42083118, "+"),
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

HAP15_METADATA: list[tuple[int, str, str, str]] = [
    (112995600, "T", "C", "WBP2NL intron (H1=T->H2=C)"),
    (113006423, "C", "A", "NDUFA6 eQTL lead (PIP=0.65)"),
    (113008657, "A", "T", "WBP2NL region (r2>=0.8)"),
    (113022031, "G", "A", "rs211502927 NAGA -2.5kb"),
    (113022488, "A", "G", "rs383837147 NAGA -2.1kb (4 het)"),
    (113023566, "C", "A", "rs211034326 NAGA -1kb (Liv ABC)"),
    (113024157, "G", "C", "rs109993994 NAGA -0.4kb"),
    (113037479, "C", "T", "rs381931283 PHETA2 I2 (PIP=0.16)"),
    (113043067, "G", "A", "rs41257417 SMDT1 E2 (PIP=0.84)"),
    (113049104, "C", "T", "rs210886649 NDUFA6 I2 (11 het excl)"),
    (113050032, "C", "T", "rs109488093 NDUFA6 I2 (3 het)"),
    (113074946, "C", "T", "CattleGTEx proxy (10 het excl)"),
    (113075723, "G", "A", "CattleGTEx lead (7 het excl)"),
    (113080802, "T", "C", "MGC127055 (12 het excl)"),
    (113093984, "A", "G", "CYP2D14 SMDT1 eQTL/iso lead"),
]

CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

TRACK2A_OUTPUTS = [
    dna_client.OutputType.RNA_SEQ,
    dna_client.OutputType.SPLICE_SITES,
    dna_client.OutputType.SPLICE_SITE_USAGE,
    dna_client.OutputType.SC_ATAC,
    dna_client.OutputType.METHYLATION,
]

TRACK2B_OUTPUTS = [
    dna_client.OutputType.RNA_SEQ,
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

def translate_cds(dna: str) -> str:
    aa: list[str] = []
    for i in range(0, len(dna) - 2, 3):
        res = CODON_TABLE[dna[i : i + 3]]
        if res == "*":
            break
        aa.append(res)
    return "".join(aa)

def apply_edits(base_seq: str, start0: int, edits: dict[int, str]) -> str:
    chars = list(base_seq)
    seq_len = len(chars)
    for pos1, nt in edits.items():
        idx = pos1 - 1 - start0
        if not (0 <= idx < seq_len):
            raise ValueError(f"Edit position chr5:{pos1} outside [{start0}, {start0 + seq_len})")
        chars[idx] = nt
    return "".join(chars)

def load_verified_chr5() -> tuple[str, dict[str, Any]]:
    seq200k = "".join(
        line.strip()
        for line in LOCAL_CHR5_FA.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith(">")
    ).upper()
    assert len(seq200k) == FA_LEN, f"Expected {FA_LEN} bp, got {len(seq200k)}"

    ucsc_sub = UCSC_CHR5_CACHE.read_text(encoding="utf-8").strip().upper()
    assert len(ucsc_sub) == 30000
    assert ucsc_sub == seq200k[113025001 - FA_START1 : 113055000 - FA_START1 + 1], "UCSC vs chr5 fasta mismatch"

    hap_df = pd.read_csv(HAP_POS_PATH, sep="\t")
    assert len(hap_df) == 15
    for idx, (pos1, h1_nt, h2_nt, _) in enumerate(HAP15_METADATA):
        assert int(hap_df.loc[idx, "pos"]) == pos1, f"Position order mismatch at {idx}"
        obs_ref = seq200k[pos1 - FA_START1]
        assert obs_ref == h1_nt, f"chr5:{pos1} bosTau9={obs_ref} != H1(G)={h1_nt}"
        assert h1_nt != h2_nt

    def seq_slice(s1: int, e1: int) -> str:
        return seq200k[s1 - FA_START1 : e1 - FA_START1 + 1]

    assert seq_slice(113041133, 113041134) == "GT", "Expected GT at 71-nt donor +1/+2"
    assert seq_slice(113041204, 113041205) == "GT", "Expected GT at E1 canonical donor +1/+2"
    assert seq_slice(113042973, 113042974) == "AG", "Expected AG at E2 acceptor -2/-1"
    assert seq_slice(113043116, 113043117) == "GT", "Expected GT at E2 donor +1/+2"
    assert seq_slice(113044427, 113044428) == "AG", "Expected AG at E3 acceptor -2/-1"

    e1_can = seq_slice(113040978, 113041203)
    e1_71 = seq_slice(113040978, 113041132)
    e2 = seq_slice(113042975, 113043115)
    e3 = seq_slice(113044429, 113044677)
    mrna_can = e1_can + e2 + e3
    mrna_71 = e1_71 + e2 + e3

    atg_offset = mrna_can.index("ATG")
    prot_can = translate_cds(mrna_can[atg_offset:])
    prot_71 = translate_cds(mrna_71[atg_offset:])
    assert len(prot_can) == 107, f"Expected 107 aa EMRE, got {len(prot_can)}"
    assert prot_71.startswith("MASGAARWL"), f"Unexpected N-terminus: {prot_71}"
    stop71_end_nt = atg_offset + 3 * len(prot_71) + 3
    e2_e3_junc_nt = len(e1_71) + len(e2)
    dist_upstream_of_last_ejc = e2_e3_junc_nt - stop71_end_nt
    stop71_codon = mrna_71[stop71_end_nt - 3 : stop71_end_nt]
    assert stop71_codon == "TAG" and dist_upstream_of_last_ejc == 73

    nmd_info = {
        "atg_genomic_pos1": 113040978 + atg_offset,
        "canonical_protein_aa": len(prot_can),
        "skip71_protein_aa": len(prot_71),
        "skip71_protein_seq": prot_71,
        "skip71_stop_codon": stop71_codon,
        "skip71_stop_end_nt": int(stop71_end_nt),
        "e2_e3_last_ejc_nt_in_skip71": int(e2_e3_junc_nt),
        "ptc_distance_upstream_of_last_ejc_nt": int(dist_upstream_of_last_ejc),
    }

    ex_df = pd.read_csv(EXON_COORDS_PATH, sep="\t")
    ex_df = ex_df[ex_df["feature"] == "exon"].copy()
    for gene, expected_ints in NEIGHBOR_CANON_JUNCTIONS.items():
        sub = ex_df[ex_df["gene"] == gene].sort_values("start")
        derived = [
            (int(sub.iloc[k]["end"]), int(sub.iloc[k + 1]["start"]) - 1, str(sub.iloc[k]["strand"]))
            for k in range(len(sub) - 1)
        ]
        assert derived == expected_ints, f"Derived intron mismatch for {gene}: {derived} vs {expected_ints}"

    print(
        f"Verified 200 kb bosTau9 chr5, 15 H1=REF SNPs, SMDT1 GT/AG motifs, "
        f"107->60 aa frameshift (TAG {dist_upstream_of_last_ejc} nt upstream of last EJC).",
        flush=True,
    )
    return seq200k, nmd_info

def build_track1_specs() -> list[dict[str, Any]]:
    specs: list[dict[str, Any]] = [
        {
            "seq_id": "H1_G_BOS_REF",
            "category": "reference",
            "pos1": "",
            "h1_to_h2": "",
            "role": "H1 (G-linked / bosTau9 ref, 47.4%)",
            "edits": {},
            "display_order": 0,
        }
    ]
    for idx, (pos1, h1_nt, h2_nt, role) in enumerate(HAP15_METADATA, start=1):
        specs.append(
            {
                "seq_id": f"SNP{idx:02d}_{pos1}_{h1_nt}_{h2_nt}",
                "category": "candidate_snv",
                "pos1": str(pos1),
                "h1_to_h2": f"{h1_nt}>{h2_nt}",
                "role": role,
                "edits": {pos1: h2_nt},
                "display_order": idx,
            }
        )
    specs.append(
        {
            "seq_id": "CREDSET_2SNP_H2",
            "category": "candidate_haplotype",
            "pos1": "113037479,113043067",
            "h1_to_h2": "C>T,G>A",
            "role": "SuSiE 2-SNP CS (rs381931283+rs41257417)",
            "edits": {113037479: "T", 113043067: "A"},
            "display_order": 16,
        }
    )
    specs.append(
        {
            "seq_id": "FULL_15SNP_H2_A_HAP",
            "category": "candidate_haplotype",
            "pos1": "15_SNPs_112995600_to_113093984",
            "h1_to_h2": "H1>H2_all15",
            "role": "Full H2 A-haplotype (15 SNPs, 39.1%)",
            "edits": {pos1: h2_nt for pos1, _, h2_nt, _ in HAP15_METADATA},
            "display_order": 17,
        }
    )
    specs.append(
        {
            "seq_id": "POSCTRL_71nt_don_113041133_G_A",
            "category": "pos_control",
            "pos1": "113041133",
            "h1_to_h2": "G>A",
            "role": "PosCtrl: 71-nt E1 donor +1 GT>AT",
            "edits": {113041133: "A"},
            "display_order": 18,
        }
    )
    specs.append(
        {
            "seq_id": "POSCTRL_Can_don_113041204_G_A",
            "category": "pos_control",
            "pos1": "113041204",
            "h1_to_h2": "G>A",
            "role": "PosCtrl: Canonical E1 donor +1 GT>AT",
            "edits": {113041204: "A"},
            "display_order": 19,
        }
    )
    return specs

def build_track2a_specs() -> list[dict[str, Any]]:
    return [
        {"seq_id": "H1_G_BOS_REF", "category": "reference", "pos1": "", "role": "H1 reference", "edits": {}},
        {"seq_id": "SNP08_113037479_C_T", "category": "candidate_snv", "pos1": "113037479", "role": "rs381931283 (PIP=0.16)", "edits": {113037479: "T"}},
        {"seq_id": "SNP09_113043067_G_A", "category": "candidate_snv", "pos1": "113043067", "role": "rs41257417 (PIP=0.84)", "edits": {113043067: "A"}},
        {"seq_id": "CREDSET_2SNP_H2", "category": "candidate_haplotype", "pos1": "113037479,113043067", "role": "SuSiE 2-SNP CS", "edits": {113037479: "T", 113043067: "A"}},
        {"seq_id": "SNP10_113049104_C_T", "category": "candidate_snv", "pos1": "113049104", "role": "rs210886649 (NDUFA6 I2)", "edits": {113049104: "T"}},
        {
            "seq_id": "INWIN_4SNP_H2",
            "category": "candidate_haplotype",
            "pos1": "113037479,113043067,113049104,113050032",
            "role": "In-window 4-SNV H2",
            "edits": {113037479: "T", 113043067: "A", 113049104: "T", 113050032: "T"},
        },
        {"seq_id": "POSCTRL_71nt_don_113041133_G_A", "category": "pos_control", "pos1": "113041133", "role": "PosCtrl: 71-nt +1 GT>AT", "edits": {113041133: "A"}},
        {"seq_id": "POSCTRL_Can_don_113041204_G_A", "category": "pos_control", "pos1": "113041204", "role": "PosCtrl: Can E1 +1 GT>AT", "edits": {113041204: "A"}},
    ]

def build_track2b_specs() -> list[dict[str, Any]]:
    return [
        {"seq_id": "H1_G_BOS_REF", "category": "reference", "pos1": "", "role": "H1 reference", "edits": {}},
        {"seq_id": "SNP09_113043067_G_A", "category": "candidate_snv", "pos1": "113043067", "role": "rs41257417 (PIP=0.84)", "edits": {113043067: "A"}},
        {"seq_id": "SNP10_113049104_C_T", "category": "candidate_snv", "pos1": "113049104", "role": "rs210886649 (NDUFA6 I2)", "edits": {113049104: "T"}},
        {"seq_id": "SNP11_113050032_C_T", "category": "candidate_snv", "pos1": "113050032", "role": "rs109488093 (NDUFA6 I2)", "edits": {113050032: "T"}},
        {
            "seq_id": "DUAL_3SNP_H2",
            "category": "candidate_haplotype",
            "pos1": "113043067,113049104,113050032",
            "role": "In-window 3-SNV H2 (TSS pair)",
            "edits": {113043067: "A", 113049104: "T", 113050032: "T"},
        },
    ]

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

def predict_t2_cached(
    api_key: str,
    track_tag: str,
    outputs: list[dna_client.OutputType],
    seq_id: str,
    sequence: str,
    condition: str,
) -> Path:
    csafe = safe_filename(condition)
    out_npz = CKPT_DIR / f"{track_tag}_{seq_id}__{csafe}.npz"
    meta_json = CKPT_DIR / f"{track_tag}_meta__{csafe}.json"
    if out_npz.exists() and out_npz.stat().st_size > 1000 and meta_json.exists():
        return out_npz

    client = make_client(api_key, rpc_timeout_sec=120)
    last_err = ""
    for attempt in range(4):
        try:
            out = client.predict_sequence(
                sequence=sequence,
                organism=dna_client.Organism.HOMO_SAPIENS,
                requested_outputs=outputs,
                condition=condition,
            )
            arrays: dict[str, np.ndarray] = {}
            meta_dict: dict[str, Any] = {}
            for ot in outputs:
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

    raise RuntimeError(f"Failed {track_tag} ({seq_id}, {condition}): {last_err}")

def predict_t3_hg38_cached(
    api_key: str,
    req_tag: str,
    iv: genome.Interval,
    var: genome.Variant,
    condition: str,
) -> Path:
    csafe = safe_filename(condition)
    out_npz = CKPT_DIR / f"t3_{req_tag}__{csafe}.npz"
    meta_json = CKPT_DIR / f"t3_meta_{req_tag}__{csafe}.json"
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

    raise RuntimeError(f"Failed T3 hg38 ({req_tag}, {condition}): {last_err}")

def assay_indices(names: list[str]) -> tuple[int, int, int]:
    idx_pa_enc = next((i for i, n in enumerate(names) if "polya" in n.lower() and "encode" in n.lower()), 0)
    idx_pa_gtex = next((i for i, n in enumerate(names) if "polya" in n.lower() and "gtex" in n.lower()), 1)
    idx_tot_enc = next((i for i, n in enumerate(names) if "total" in n.lower() and "encode" in n.lower()), 2)
    return idx_pa_enc, idx_pa_gtex, idx_tot_enc

def compute_smdt1_metrics(
    jmap: dict[tuple[int, int, str], np.ndarray],
    idx_pa_enc: int,
    idx_pa_gtex: int,
    idx_tot_enc: int,
    neighbor_flux: bool = True,
) -> dict[str, float]:
    res: dict[str, float] = {}
    for jname, coord in BOVINE_SMDT1_JUNCTIONS.items():
        vals = jmap.get(coord, np.zeros(3, dtype=float))
        res[f"{jname}_pa_enc"] = float(vals[idx_pa_enc])
        res[f"{jname}_pa_gtex"] = float(vals[idx_pa_gtex])
        res[f"{jname}_tot_enc"] = float(vals[idx_tot_enc])
        res[f"{jname}_polya_mean"] = float(0.5 * (vals[idx_pa_enc] + vals[idx_pa_gtex]))
        res[f"{jname}_mean"] = float(np.mean(vals))

    for suf in ("mean", "pa_enc", "pa_gtex", "tot_enc", "polya_mean"):
        j71 = res[f"j_71nt_{suf}"]
        jcan = res[f"j_can_E1E2_{suf}"]
        je23 = res[f"j_can_E2E3_{suf}"]
        res[f"psi_71nt_pct_{suf}"] = 100.0 * j71 / (j71 + jcan + 1e-12)
        res[f"smdt1_can_flux_{suf}"] = 0.5 * (jcan + je23)

    res["cryptic_e1_sum_mean"] = float(
        res["j_crypt_113040878_mean"] + res["j_crypt_113041050_mean"] + res["j_crypt_113041154_mean"]
    )
    if neighbor_flux:
        for gene, coords in NEIGHBOR_CANON_JUNCTIONS.items():
            gvals = [float(np.mean(jmap.get(c, np.zeros(3, dtype=float)))) for c in coords]
            res[f"{gene.lower()}_flux_mean"] = float(np.mean(gvals))
    return res

def extract_track1(specs: list[dict[str, Any]]) -> tuple[pd.DataFrame, pd.DataFrame]:
    rows: list[dict[str, Any]] = []
    arc_rows: list[dict[str, Any]] = []

    for c in OBSERVED_SJ_CONDITIONS:
        cond = c["condition"]
        csafe = safe_filename(cond)
        meta = json.loads((CKPT_DIR / f"t1_meta__{csafe}.json").read_text(encoding="utf-8"))
        idx_pa_enc, idx_pa_gtex, idx_tot_enc = assay_indices(meta.get("name", []))

        def load_jmap(sid: str) -> tuple[dict[tuple[int, int, str], np.ndarray], int]:
            d = np.load(CKPT_DIR / f"t1_{sid}__{csafe}.npz")
            jm: dict[tuple[int, int, str], np.ndarray] = {}
            for gs, ge, st, vals in zip(d["starts0"], d["ends0"], d["strands"], d["values"]):
                jm[(int(gs), int(ge), str(st))] = np.asarray(vals, dtype=float)
            return jm, int(len(d["starts0"]))

        ref_jm, _ = load_jmap("H1_G_BOS_REF")
        for (gs, ge, st), vals in sorted(ref_jm.items()):
            in_smdt1 = st == "+" and 113040500 <= gs <= 113045000 and 113040500 <= ge <= 113045000
            in_ndufa6 = st == "-" and 113045800 <= gs <= 113057000 and 113045800 <= ge <= 113057000
            if in_smdt1 or in_ndufa6:
                arc_rows.append(
                    {
                        "gene": "SMDT1" if in_smdt1 else "NDUFA6",
                        "condition": cond,
                        "short_label": c["short_label"],
                        "lineage": c["lineage"],
                        "display_order": c["display_order"],
                        "start0": gs,
                        "end0": ge,
                        "strand": st,
                        "span_bp": ge - gs,
                        "pa_encode": float(vals[idx_pa_enc]),
                        "pa_gtex": float(vals[idx_pa_gtex]),
                        "tot_encode": float(vals[idx_tot_enc]),
                        "polya_mean": float(0.5 * (vals[idx_pa_enc] + vals[idx_pa_gtex])),
                        "mean_val": float(np.mean(vals)),
                        "is_71nt_donor": (gs == 113041132 and ge == 113042974 and st == "+"),
                        "is_canon_e1e2": (gs == 113041203 and ge == 113042974 and st == "+"),
                    }
                )

        ref_m = compute_smdt1_metrics(ref_jm, idx_pa_enc, idx_pa_gtex, idx_tot_enc, neighbor_flux=True)

        for spec in specs:
            sid = spec["seq_id"]
            jm, n_tot = load_jmap(sid)
            m = compute_smdt1_metrics(jm, idx_pa_enc, idx_pa_gtex, idx_tot_enc, neighbor_flux=True)
            row: dict[str, Any] = {
                "seq_id": sid,
                "category": spec["category"],
                "pos1": spec["pos1"],
                "h1_to_h2": spec["h1_to_h2"],
                "role": spec["role"],
                "seq_display_order": spec["display_order"],
                "condition": cond,
                "short_label": c["short_label"],
                "lineage": c["lineage"],
                "cond_display_order": c["display_order"],
                "n_total_junctions": n_tot,
                "ref_psi_71nt_pct_mean": ref_m["psi_71nt_pct_mean"],
                "dPSI_71nt_pct_mean": m["psi_71nt_pct_mean"] - ref_m["psi_71nt_pct_mean"],
                "dPSI_71nt_pct_polya": m["psi_71nt_pct_polya_mean"] - ref_m["psi_71nt_pct_polya_mean"],
                "dPSI_71nt_pct_tot": m["psi_71nt_pct_tot_enc"] - ref_m["psi_71nt_pct_tot_enc"],
                "log2FC_psi_71nt_mean": float(np.log2((m["psi_71nt_pct_mean"] + 1e-6) / (ref_m["psi_71nt_pct_mean"] + 1e-6))),
                "tot_vs_polya_psi71_ratio": float((m["psi_71nt_pct_tot_enc"] + 1e-9) / (m["psi_71nt_pct_polya_mean"] + 1e-9)),
                "ref_smdt1_can_flux_mean": ref_m["smdt1_can_flux_mean"],
                "d_smdt1_can_flux_mean": m["smdt1_can_flux_mean"] - ref_m["smdt1_can_flux_mean"],
                "lfc_smdt1_can_flux_mean": float(np.log2((m["smdt1_can_flux_mean"] + 1e-4) / (ref_m["smdt1_can_flux_mean"] + 1e-4))),
                "d_j_71nt_mean": m["j_71nt_mean"] - ref_m["j_71nt_mean"],
                "d_j_can_E1E2_mean": m["j_can_E1E2_mean"] - ref_m["j_can_E1E2_mean"],
                "d_j_can_E2E3_mean": m["j_can_E2E3_mean"] - ref_m["j_can_E2E3_mean"],
                "d_cryptic_e1_sum_mean": m["cryptic_e1_sum_mean"] - ref_m["cryptic_e1_sum_mean"],
                "d_ndufa6_flux_mean": m["ndufa6_flux_mean"] - ref_m["ndufa6_flux_mean"],
                "lfc_ndufa6_flux_mean": float(np.log2((m["ndufa6_flux_mean"] + 1e-4) / (ref_m["ndufa6_flux_mean"] + 1e-4))),
                "d_pheta2_flux_mean": m["pheta2_flux_mean"] - ref_m["pheta2_flux_mean"],
                "lfc_pheta2_flux_mean": float(np.log2((m["pheta2_flux_mean"] + 1e-4) / (ref_m["pheta2_flux_mean"] + 1e-4))),
                "d_naga_flux_mean": m["naga_flux_mean"] - ref_m["naga_flux_mean"],
                "lfc_naga_flux_mean": float(np.log2((m["naga_flux_mean"] + 1e-4) / (ref_m["naga_flux_mean"] + 1e-4))),
            }
            row.update(m)
            rows.append(row)

    return pd.DataFrame(rows), pd.DataFrame(arc_rows)

def extract_track2a(specs: list[dict[str, Any]], core_conds: pd.DataFrame) -> pd.DataFrame:
    def mask_interval(s1: int, e1: int) -> np.ndarray:
        m = np.zeros(LEN_16K, dtype=bool)
        m[s1 - 1 - S0_2A : e1 - S0_2A] = True
        return m

    m_e1_core = mask_interval(113040978, 113041132)
    m_ext71 = mask_interval(113041133, 113041203)
    m_e2 = mask_interval(113042975, 113043115)
    m_e3 = mask_interval(113044429, 113044677)
    m_smdt1_all = m_e1_core | m_ext71 | m_e2 | m_e3
    m_flank_e1e2 = m_e1_core | m_e2

    assert m_ext71.sum() == 71
    assert m_e1_core.sum() == 155
    assert m_e2.sum() == 141

    def slice_250(pos1: int) -> slice:
        idx = pos1 - 1 - S0_2A
        return slice(max(0, idx - 250), min(LEN_16K, idx + 251))

    sl_113037479 = slice_250(113037479)
    sl_113043067 = slice_250(113043067)
    sl_113049104 = slice_250(113049104)

    rows: list[dict[str, Any]] = []
    for _, c in core_conds.iterrows():
        cond = str(c["condition"])
        csafe = safe_filename(cond)
        meta = json.loads((CKPT_DIR / f"t2a_meta__{csafe}.json").read_text(encoding="utf-8"))
        rna_strands = np.array(meta["rna_seq"]["strand"])
        rna_plus = np.where((rna_strands == "+") | (rna_strands == "."))[0]
        if len(rna_plus) == 0:
            rna_plus = np.arange(len(rna_strands))

        ss_names = meta["splice_sites"]["name"]
        ss_strands = meta["splice_sites"]["strand"]
        don_col = [i for i, (n, st) in enumerate(zip(ss_names, ss_strands)) if "donor" in n and st == "+"][0]
        acc_col = [i for i, (n, st) in enumerate(zip(ss_names, ss_strands)) if "acceptor" in n and st == "+"][0]
        su_plus = np.where(np.array(meta["splice_site_usage"]["strand"]) == "+")[0]
        meth_names = meta["methylation"]["name"]
        snmc_idx = [i for i, n in enumerate(meth_names) if "snmC" in n]
        wgbs_idx = [i for i, n in enumerate(meth_names) if "WGBS" in n]

        def summarize_2a(sid: str) -> dict[str, float]:
            npz = np.load(CKPT_DIR / f"t2a_{sid}__{csafe}.npz")
            rna = npz["rna_seq"][:, rna_plus].mean(axis=1)
            ss = npz["splice_sites"]
            su = npz["splice_site_usage"][:, su_plus].mean(axis=1)
            sc = npz["sc_atac"].mean(axis=1)
            meth = npz["methylation"]

            e1_core = float(rna[m_e1_core].mean())
            ext71 = float(rna[m_ext71].mean())
            e2 = float(rna[m_e2].mean())
            e3 = float(rna[m_e3].mean())
            flk = 0.5 * (e1_core + e2)
            ratio = (ext71 + 1e-5) / (flk + 1e-5)

            def peak(arr: np.ndarray, pos1: int) -> float:
                i = pos1 - 1 - S0_2A
                return float(arr[max(0, i - 2) : min(LEN_16K, i + 3)].max())

            return {
                "e1_core_rna": e1_core,
                "e1_ext71_rna": ext71,
                "e2_rna": e2,
                "e3_rna": e3,
                "smdt1_exonic_rna": float(rna[m_smdt1_all].mean()),
                "flank_e1e2_rna": float(flk),
                "ext71_to_e1e2_ratio": float(ratio),
                "ss_71nt_don": peak(ss[:, don_col], 113041132),
                "ss_can_don": peak(ss[:, don_col], 113041203),
                "ss_e2_acc": peak(ss[:, acc_col], 113042975),
                "ss_e2_don": peak(ss[:, don_col], 113043115),
                "ssu_71nt_don": peak(su, 113041132),
                "ssu_can_don": peak(su, 113041203),
                "ssu_e2_don": peak(su, 113043115),
                "sc_atac_113037479": float(sc[sl_113037479].mean()),
                "sc_atac_113043067": float(sc[sl_113043067].mean()),
                "sc_atac_113049104": float(sc[sl_113049104].mean()),
                "snmc_113043067": float(meth[sl_113043067][:, snmc_idx].mean()) if snmc_idx else np.nan,
                "wgbs_113043067": float(meth[sl_113043067][:, wgbs_idx].mean()) if wgbs_idx else np.nan,
            }

        ref_m = summarize_2a("H1_G_BOS_REF")
        for spec in specs:
            m = summarize_2a(spec["seq_id"])
            row: dict[str, Any] = {
                "seq_id": spec["seq_id"],
                "category": spec["category"],
                "pos1": spec["pos1"],
                "role": spec["role"],
                "condition": cond,
                "short_label": str(c["short_label"]),
                "display_order": int(c["display_order"]),
                "delta_ext71_ratio": m["ext71_to_e1e2_ratio"] - ref_m["ext71_to_e1e2_ratio"],
                "log2FC_ext71_rel_e1e2": float(np.log2(m["ext71_to_e1e2_ratio"] / ref_m["ext71_to_e1e2_ratio"])),
                "log2FC_smdt1_exonic": float(np.log2((m["smdt1_exonic_rna"] + 1e-5) / (ref_m["smdt1_exonic_rna"] + 1e-5))),
                "log2FC_e2_rna": float(np.log2((m["e2_rna"] + 1e-5) / (ref_m["e2_rna"] + 1e-5))),
                "d_ss_71nt_don": m["ss_71nt_don"] - ref_m["ss_71nt_don"],
                "d_ss_can_don": m["ss_can_don"] - ref_m["ss_can_don"],
                "d_ssu_71nt_don": m["ssu_71nt_don"] - ref_m["ssu_71nt_don"],
                "d_ssu_can_don": m["ssu_can_don"] - ref_m["ssu_can_don"],
                "sc_atac_lfc_113037479": float(np.log2((m["sc_atac_113037479"] + 1e-4) / (ref_m["sc_atac_113037479"] + 1e-4))),
                "sc_atac_lfc_113043067": float(np.log2((m["sc_atac_113043067"] + 1e-4) / (ref_m["sc_atac_113043067"] + 1e-4))),
                "sc_atac_lfc_113049104": float(np.log2((m["sc_atac_113049104"] + 1e-4) / (ref_m["sc_atac_113049104"] + 1e-4))),
            }
            row.update(m)
            rows.append(row)
    return pd.DataFrame(rows)

def extract_track2b(specs: list[dict[str, Any]], core_conds: pd.DataFrame) -> pd.DataFrame:
    def mask_exons(coords: list[tuple[int, int]]) -> np.ndarray:
        m = np.zeros(LEN_16K, dtype=bool)
        for s1, e1 in coords:
            m[s1 - 1 - S0_2B : e1 - S0_2B] = True
        return m

    m_smdt1 = mask_exons([(113040978, 113041203), (113042975, 113043115), (113044429, 113044677)])
    m_ndufa6 = mask_exons([(113045844, 113045993), (113046689, 113046804), (113056636, 113056944)])

    def slice_250(pos1: int) -> slice:
        idx = pos1 - 1 - S0_2B
        return slice(max(0, idx - 250), min(LEN_16K, idx + 251))

    sl_smdt1_tss = slice_250(113040978)
    sl_ndufa6_tss = slice_250(113056944)
    sl_rs210886649 = slice_250(113049104)

    rows: list[dict[str, Any]] = []
    for _, c in core_conds.iterrows():
        cond = str(c["condition"])
        csafe = safe_filename(cond)
        meta = json.loads((CKPT_DIR / f"t2b_meta__{csafe}.json").read_text(encoding="utf-8"))
        rna_strands = np.array(meta["rna_seq"]["strand"])
        rna_plus = np.where((rna_strands == "+") | (rna_strands == "."))[0]
        rna_minus = np.where((rna_strands == "-") | (rna_strands == "."))[0]
        if len(rna_plus) == 0:
            rna_plus = np.arange(len(rna_strands))
        if len(rna_minus) == 0:
            rna_minus = np.arange(len(rna_strands))

        def summarize_2b(sid: str) -> dict[str, float]:
            npz = np.load(CKPT_DIR / f"t2b_{sid}__{csafe}.npz")
            rna_p = npz["rna_seq"][:, rna_plus].mean(axis=1)
            rna_m = npz["rna_seq"][:, rna_minus].mean(axis=1)
            sc = npz["sc_atac"].mean(axis=1)
            return {
                "smdt1_exonic_rna_plus": float(rna_p[m_smdt1].mean()),
                "ndufa6_exonic_rna_minus": float(rna_m[m_ndufa6].mean()),
                "sc_atac_smdt1_tss": float(sc[sl_smdt1_tss].mean()),
                "sc_atac_ndufa6_tss": float(sc[sl_ndufa6_tss].mean()),
                "sc_atac_rs210886649": float(sc[sl_rs210886649].mean()),
            }

        ref_m = summarize_2b("H1_G_BOS_REF")
        for spec in specs:
            m = summarize_2b(spec["seq_id"])
            rows.append(
                {
                    "seq_id": spec["seq_id"],
                    "category": spec["category"],
                    "pos1": spec["pos1"],
                    "role": spec["role"],
                    "condition": cond,
                    "short_label": str(c["short_label"]),
                    "display_order": int(c["display_order"]),
                    "smdt1_exonic_lfc": float(np.log2((m["smdt1_exonic_rna_plus"] + 1e-5) / (ref_m["smdt1_exonic_rna_plus"] + 1e-5))),
                    "ndufa6_exonic_lfc": float(np.log2((m["ndufa6_exonic_rna_minus"] + 1e-5) / (ref_m["ndufa6_exonic_rna_minus"] + 1e-5))),
                    "sc_atac_smdt1_tss_lfc": float(np.log2((m["sc_atac_smdt1_tss"] + 1e-4) / (ref_m["sc_atac_smdt1_tss"] + 1e-4))),
                    "sc_atac_ndufa6_tss_lfc": float(np.log2((m["sc_atac_ndufa6_tss"] + 1e-4) / (ref_m["sc_atac_ndufa6_tss"] + 1e-4))),
                    "sc_atac_rs210886649_lfc": float(np.log2((m["sc_atac_rs210886649"] + 1e-4) / (ref_m["sc_atac_rs210886649"] + 1e-4))),
                    **m,
                }
            )
    return pd.DataFrame(rows)

def extract_track3(hg38_configs: list[dict[str, Any]]) -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    for cfg in hg38_configs:
        req_tag = cfg["req_tag"]
        ref_flip = bool(cfg["projection_ref_flip"])
        for c in OBSERVED_SJ_CONDITIONS:
            cond = c["condition"]
            csafe = safe_filename(cond)
            meta = json.loads((CKPT_DIR / f"t3_meta_{req_tag}__{csafe}.json").read_text(encoding="utf-8"))
            idx_pa_enc, idx_pa_gtex, idx_tot_enc = assay_indices(meta.get("name", []))
            d = np.load(CKPT_DIR / f"t3_{req_tag}__{csafe}.npz")

            def compute_hg(prefix: str) -> dict[str, float]:
                jm: dict[tuple[int, int, str], np.ndarray] = {}
                for gs, ge, st, vals in zip(d[f"{prefix}_starts0"], d[f"{prefix}_ends0"], d[f"{prefix}_strands"], d[f"{prefix}_values"]):
                    jm[(int(gs), int(ge), str(st))] = np.asarray(vals, dtype=float)
                out: dict[str, float] = {}
                for jname, coord in HUMAN_SMDT1_JUNCTIONS.items():
                    vals = jm.get(coord, np.zeros(3, dtype=float))
                    out[f"{jname}_pa_enc"] = float(vals[idx_pa_enc])
                    out[f"{jname}_pa_gtex"] = float(vals[idx_pa_gtex])
                    out[f"{jname}_tot_enc"] = float(vals[idx_tot_enc])
                    out[f"{jname}_polya_mean"] = float(0.5 * (vals[idx_pa_enc] + vals[idx_pa_gtex]))
                    out[f"{jname}_mean"] = float(np.mean(vals))
                for suf in ("mean", "polya_mean", "tot_enc"):
                    j49 = out[f"j_alt49_{suf}"]
                    jcan = out[f"j_can_E1E2_{suf}"]
                    je23 = out[f"j_can_E2E3_{suf}"]
                    out[f"psi_alt49_pct_{suf}"] = 100.0 * j49 / (j49 + jcan + 1e-12)
                    out[f"smdt1_can_flux_{suf}"] = 0.5 * (jcan + je23)
                ndu_vals = [float(np.mean(vals)) for (_, _, st), vals in jm.items() if st == "-"]
                out["hg38_minus_strand_flux_sum"] = float(sum(ndu_vals))
                return out

            m_ref = compute_hg("ref")
            m_alt = compute_hg("alt")
            cattle_alt = m_ref if ref_flip else m_alt
            cattle_ref = m_alt if ref_flip else m_ref

            rows.append(
                {
                    "req_tag": req_tag,
                    "request_id": cfg["request_id"],
                    "cow_site": cfg["cow_site"],
                    "projection_ref_flip": ref_flip,
                    "condition": cond,
                    "short_label": c["short_label"],
                    "lineage": c["lineage"],
                    "display_order": c["display_order"],
                    "cattle_ref_psi_alt49_pct_mean": cattle_ref["psi_alt49_pct_mean"],
                    "cattle_alt_psi_alt49_pct_mean": cattle_alt["psi_alt49_pct_mean"],
                    "cattle_alt_minus_ref_dPSI_alt49_pct": cattle_alt["psi_alt49_pct_mean"] - cattle_ref["psi_alt49_pct_mean"],
                    "cattle_ref_psi_alt49_polya_pct": cattle_ref["psi_alt49_pct_polya_mean"],
                    "cattle_ref_psi_alt49_tot_pct": cattle_ref["psi_alt49_pct_tot_enc"],
                    "tot_vs_polya_psi49_ratio": float((cattle_ref["psi_alt49_pct_tot_enc"] + 1e-9) / (cattle_ref["psi_alt49_pct_polya_mean"] + 1e-9)),
                    "cattle_ref_smdt1_can_flux_mean": cattle_ref["smdt1_can_flux_mean"],
                    "cattle_alt_smdt1_can_flux_mean": cattle_alt["smdt1_can_flux_mean"],
                    "cattle_alt_minus_ref_d_flux": cattle_alt["smdt1_can_flux_mean"] - cattle_ref["smdt1_can_flux_mean"],
                    "cattle_alt_minus_ref_lfc_flux": float(np.log2((cattle_alt["smdt1_can_flux_mean"] + 1e-4) / (cattle_ref["smdt1_can_flux_mean"] + 1e-4))),
                    "cattle_alt_minus_ref_d_alt49_flux": cattle_alt["j_alt49_mean"] - cattle_ref["j_alt49_mean"],
                    "cattle_alt_minus_ref_d_e1e2_flux": cattle_alt["j_can_E1E2_mean"] - cattle_ref["j_can_E1E2_mean"],
                    "cattle_alt_minus_ref_d_e2e3_flux": cattle_alt["j_can_E2E3_mean"] - cattle_ref["j_can_E2E3_mean"],
                }
            )
    return pd.DataFrame(rows)

def extract_arma_4genes_14cells() -> pd.DataFrame:
    target_genes = {"NAGA", "PHETA2", "SMDT1", "NDUFA6"}
    cond_meta = pd.read_csv(CONDITIONS_PATH, sep="\t").set_index("condition")
    rows: list[dict[str, Any]] = []
    for req_id, cow_site, flip in [
        ("chr22_42082017_G_A_41557728", "chr5:113043067", False),
        ("chr22_42143793_G_A_41619504", "chr5:113093984", True),
    ]:
        sign = -1.0 if flip else 1.0
        for p in sorted(ARMA_CKPT_DIR.glob(f"{req_id}__*.tsv.gz")):
            df = pd.read_csv(p, sep="\t")
            sub = df[df["gene_name"].isin(target_genes)].copy()
            if sub.empty:
                continue
            cond = str(sub["condition"].iloc[0])
            short_label = str(cond_meta.loc[cond, "short_label"]) if cond in cond_meta.index else cond
            disp = int(cond_meta.loc[cond, "display_order"]) if cond in cond_meta.index else 99
            for (gname, ot, vs), grp in sub.groupby(["gene_name", "output_type", "variant_scorer"]):
                raw_mean = float(grp["raw_score"].mean())
                is_signed = bool(grp["is_signed_scorer"].iloc[0])
                cattle_signed = raw_mean * sign if is_signed else raw_mean
                rows.append(
                    {
                        "request_id": req_id,
                        "cow_site": cow_site,
                        "projection_ref_flip": flip,
                        "condition": cond,
                        "short_label": short_label,
                        "display_order": disp,
                        "gene_name": gname,
                        "output_type": ot,
                        "variant_scorer": vs,
                        "is_signed_scorer": is_signed,
                        "n_tracks": int(len(grp)),
                        "raw_mean": raw_mean,
                        "cattle_signed_mean": cattle_signed,
                    }
                )
    return pd.DataFrame(rows).sort_values(["cow_site", "display_order", "gene_name", "output_type", "variant_scorer"])

def main() -> None:
    load_dotenv(ENV_PATH)
    api_key = os.environ.get("ALPHAGENOME_API_KEY", "").strip()
    if not api_key:
        raise RuntimeError(f"ALPHAGENOME_API_KEY missing in {ENV_PATH}")

    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    seq200k, nmd_info = load_verified_chr5()

    req_df = pd.read_csv(REQUESTS_PATH, sep="\t")
    elig_df = pd.read_csv(ELIGIBILITY_PATH, sep="\t")
    hg38_configs: list[dict[str, Any]] = []
    for req_tag, req_id, cow_site in [
        ("hg38_42082017", "chr22_42082017_G_A_41557728", "chr5:113043067"),
        ("hg38_42143793", "chr22_42143793_G_A_41619504", "chr5:113093984"),
    ]:
        r = req_df[req_df["request_id"] == req_id].iloc[0]
        e = elig_df[(elig_df["gene"] == "SMDT1") & (elig_df["cow_site"] == cow_site)].iloc[0]
        flip = str(e["projection_ref_flip"]).lower() == "true"
        hg38_configs.append(
            {
                "req_tag": req_tag,
                "request_id": req_id,
                "cow_site": cow_site,
                "projection_ref_flip": flip,
                "interval": genome.Interval(str(r["chromosome"]), int(r["start0"]), int(r["end0"])),
                "variant": genome.Variant(str(r["chromosome"]), int(r["position1"]), str(r["reference"]), str(r["alternate"])),
            }
        )
    print(f"Verified hg38 Track 3 requests: {[c['request_id'] + ' flip=' + str(c['projection_ref_flip']) for c in hg38_configs]}", flush=True)

    t1_specs = build_track1_specs()
    t2a_specs = build_track2a_specs()
    t2b_specs = build_track2b_specs()

    base_100k = seq200k[(S0_100K + 1) - FA_START1 : (S0_100K + LEN_100K + 1) - FA_START1]
    base_2a = seq200k[(S0_2A + 1) - FA_START1 : (S0_2A + LEN_16K + 1) - FA_START1]
    base_2b = seq200k[(S0_2B + 1) - FA_START1 : (S0_2B + LEN_16K + 1) - FA_START1]
    assert len(base_100k) == LEN_100K and len(base_2a) == LEN_16K and len(base_2b) == LEN_16K

    seqs_100k = {s["seq_id"]: apply_edits(base_100k, S0_100K, s["edits"]) for s in t1_specs}
    seqs_2a = {s["seq_id"]: apply_edits(base_2a, S0_2A, s["edits"]) for s in t2a_specs}
    seqs_2b = {s["seq_id"]: apply_edits(base_2b, S0_2B, s["edits"]) for s in t2b_specs}

    cond_df = pd.read_csv(CONDITIONS_PATH, sep="\t")
    core_conds = cond_df[cond_df["armB_core6"].astype(str).str.lower() == "true"].sort_values("display_order")
    assert len(core_conds) == 6

    t0 = time.time()
    print("=== Running Track 1: 20 native 100 KB bosTau9 seqs x 11 conditions (220 RPCs) ===", flush=True)
    jobs_t1 = [(s["seq_id"], seqs_100k[s["seq_id"]], c["condition"]) for s in t1_specs for c in OBSERVED_SJ_CONDITIONS]
    done = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(predict_t1_cached, api_key, sid, seq, cond) for sid, seq, cond in jobs_t1]
        for fut in as_completed(futs):
            fut.result()
            done += 1
            if done % 44 == 0 or done == len(jobs_t1):
                print(f"  Track 1 progress: {done}/{len(jobs_t1)} ({time.time() - t0:.1f}s)", flush=True)

    print("=== Running Track 2A: 8 16-KB W_CS_SMDT1 seqs x 6 droplet SC conditions (48 RPCs) ===", flush=True)
    t1_time = time.time()
    jobs_t2a = [(s["seq_id"], seqs_2a[s["seq_id"]], str(c["condition"])) for s in t2a_specs for _, c in core_conds.iterrows()]
    done = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(predict_t2_cached, api_key, "t2a", TRACK2A_OUTPUTS, sid, seq, cond) for sid, seq, cond in jobs_t2a]
        for fut in as_completed(futs):
            fut.result()
            done += 1
            if done % 16 == 0 or done == len(jobs_t2a):
                print(f"  Track 2A progress: {done}/{len(jobs_t2a)} ({time.time() - t1_time:.1f}s)", flush=True)

    print("=== Running Track 2B: 5 16-KB W_DUAL_TSS seqs x 6 droplet SC conditions (30 RPCs) ===", flush=True)
    t2_time = time.time()
    jobs_t2b = [(s["seq_id"], seqs_2b[s["seq_id"]], str(c["condition"])) for s in t2b_specs for _, c in core_conds.iterrows()]
    done = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(predict_t2_cached, api_key, "t2b", TRACK2B_OUTPUTS, sid, seq, cond) for sid, seq, cond in jobs_t2b]
        for fut in as_completed(futs):
            fut.result()
            done += 1
            if done % 15 == 0 or done == len(jobs_t2b):
                print(f"  Track 2B progress: {done}/{len(jobs_t2b)} ({time.time() - t2_time:.1f}s)", flush=True)

    print("=== Running Track 3: 2 hg38 1-Mb variants x 11 conditions (22 RPCs) ===", flush=True)
    t3_time = time.time()
    jobs_t3 = [(cfg["req_tag"], cfg["interval"], cfg["variant"], c["condition"]) for cfg in hg38_configs for c in OBSERVED_SJ_CONDITIONS]
    with ThreadPoolExecutor(max_workers=4) as pool:
        futs = [pool.submit(predict_t3_hg38_cached, api_key, tag, iv, var, cond) for tag, iv, var, cond in jobs_t3]
        for fut in as_completed(futs):
            fut.result()
    print(f"  Track 3 finished ({time.time() - t3_time:.1f}s)", flush=True)

    df_t1, df_arcs = extract_track1(t1_specs)
    df_t2a = extract_track2a(t2a_specs, core_conds)
    df_t2b = extract_track2b(t2b_specs, core_conds)
    df_t3 = extract_track3(hg38_configs)
    df_arma = extract_arma_4genes_14cells()

    p1 = RESULTS_DIR / "smdt1_chain_100kb_junctions.tsv"
    p_arcs = RESULTS_DIR / "smdt1_chain_100kb_all_smdt1_arcs.tsv"
    p2a = RESULTS_DIR / "smdt1_chain_16kb_droplet_sc.tsv"
    p2b = RESULTS_DIR / "smdt1_chain_16kb_dual_tss_ndufa6.tsv"
    p3 = RESULTS_DIR / "smdt1_chain_hg38_ortholog_junctions.tsv"
    parma = RESULTS_DIR / "smdt1_chain_armA_4genes_14cells.tsv"

    df_t1.to_csv(p1, sep="\t", index=False)
    df_arcs.to_csv(p_arcs, sep="\t", index=False)
    df_t2a.to_csv(p2a, sep="\t", index=False)
    df_t2b.to_csv(p2b, sep="\t", index=False)
    df_t3.to_csv(p3, sep="\t", index=False)
    df_arma.to_csv(parma, sep="\t", index=False)

    assert len(df_t1) == 220, f"Expected 220 Track 1 rows, got {len(df_t1)}"
    assert len(df_t2a) == 48, f"Expected 48 Track 2A rows, got {len(df_t2a)}"
    assert len(df_t2b) == 30, f"Expected 30 Track 2B rows, got {len(df_t2b)}"
    assert len(df_t3) == 22, f"Expected 22 Track 3 rows, got {len(df_t3)}"

    pc_71 = df_t1[df_t1["seq_id"] == "POSCTRL_71nt_don_113041133_G_A"]
    pc_can = df_t1[df_t1["seq_id"] == "POSCTRL_Can_don_113041204_G_A"]
    assert (pc_71["j_71nt_mean"] == 0.0).all(), "71-nt +1G>A did not abolish j_71nt!"
    assert (pc_71["d_j_can_E1E2_mean"] > 0.0).all(), "71-nt +1G>A did not increase canonical donor!"
    assert (pc_can["j_can_E1E2_mean"] == 0.0).all(), "Canonical +1G>A did not abolish j_can_E1E2!"
    assert (pc_can["dPSI_71nt_pct_mean"] > 70.0).all(), "Canonical +1G>A did not shift PSI_71nt > 70 pp!"

    pc2_can = df_t2a[df_t2a["seq_id"] == "POSCTRL_Can_don_113041204_G_A"]
    assert (pc2_can["log2FC_ext71_rel_e1e2"] < -0.25).all(), "Track 2A Canonical KO did not deplete 71-nt extension!"

    print("\n=== Positive controls check ===", flush=True)
    print(f"Track 1 71-nt KO dPSI range: {pc_71['dPSI_71nt_pct_mean'].min():.2f} to {pc_71['dPSI_71nt_pct_mean'].max():.2f} pp; dCan min={pc_71['d_j_can_E1E2_mean'].min():.2f}", flush=True)
    print(f"Track 1 Can KO dPSI range:   +{pc_can['dPSI_71nt_pct_mean'].min():.2f} to +{pc_can['dPSI_71nt_pct_mean'].max():.2f} pp", flush=True)
    print(f"Track 2A Can KO ext71 LFC:   {pc2_can['log2FC_ext71_rel_e1e2'].min():.3f} to {pc2_can['log2FC_ext71_rel_e1e2'].max():.3f}", flush=True)

    wasp2 = json.loads(WASP2_SS_JSON.read_text(encoding="utf-8"))
    med_df = pd.read_csv(MEDIATION_PATH, sep="\t")
    trans_df = pd.read_csv(TRANS_PATH, sep="\t")
    skip_df = pd.read_csv(SKIP_SCAN_PATH, sep="\t")
    lap3_sum = json.loads(LAP3_SUMMARY_PATH.read_text(encoding="utf-8"))

    ref_t1 = df_t1[df_t1["seq_id"] == "H1_G_BOS_REF"]
    cand_t1 = df_t1[df_t1["category"].isin(["candidate_snv", "candidate_haplotype"])]
    lead_t1 = df_t1[df_t1["seq_id"] == "SNP09_113043067_G_A"]
    h2_t1 = df_t1[df_t1["seq_id"] == "FULL_15SNP_H2_A_HAP"]

    summary = {
        "n_calls": {"track1": 220, "track2a": 48, "track2b": 30, "track3": 22, "total": 320},
        "nmd_geometry": nmd_info,
        "baseline_100kb": ref_t1[
            [
                "short_label",
                "psi_71nt_pct_mean",
                "psi_71nt_pct_polya_mean",
                "psi_71nt_pct_tot_enc",
                "tot_vs_polya_psi71_ratio",
                "j_71nt_mean",
                "j_can_E1E2_mean",
                "j_can_E2E3_mean",
                "smdt1_can_flux_mean",
                "ndufa6_flux_mean",
            ]
        ].to_dict(orient="records"),
        "track1_candidate_summary": {
            "max_abs_dPSI_71nt_pct": float(cand_t1["dPSI_71nt_pct_mean"].abs().max()),
            "lead_dPSI_71nt_min": float(lead_t1["dPSI_71nt_pct_mean"].min()),
            "lead_dPSI_71nt_max": float(lead_t1["dPSI_71nt_pct_mean"].max()),
            "h2_15snp_dPSI_71nt_min": float(h2_t1["dPSI_71nt_pct_mean"].min()),
            "h2_15snp_dPSI_71nt_max": float(h2_t1["dPSI_71nt_pct_mean"].max()),
            "lead_d_smdt1_can_flux_min": float(lead_t1["d_smdt1_can_flux_mean"].min()),
            "lead_d_smdt1_can_flux_max": float(lead_t1["d_smdt1_can_flux_mean"].max()),
            "h2_15snp_d_smdt1_can_flux_min": float(h2_t1["d_smdt1_can_flux_mean"].min()),
            "h2_15snp_d_smdt1_can_flux_max": float(h2_t1["d_smdt1_can_flux_mean"].max()),
            "h2_15snp_d_ndufa6_flux_min": float(h2_t1["d_ndufa6_flux_mean"].min()),
            "h2_15snp_d_ndufa6_flux_max": float(h2_t1["d_ndufa6_flux_mean"].max()),
        },
        "track1_posctrls": {
            "pos71_dPSI_min": float(pc_71["dPSI_71nt_pct_mean"].min()),
            "pos71_dPSI_max": float(pc_71["dPSI_71nt_pct_mean"].max()),
            "posCan_dPSI_min": float(pc_can["dPSI_71nt_pct_mean"].min()),
            "posCan_dPSI_max": float(pc_can["dPSI_71nt_pct_mean"].max()),
        },
        "track3_hg38_summary": {
            site: {
                f"{col}_{stat}": float(val)
                for (col, stat), val in grp[
                    [
                        "cattle_ref_psi_alt49_pct_mean",
                        "cattle_alt_minus_ref_dPSI_alt49_pct",
                        "tot_vs_polya_psi49_ratio",
                        "cattle_alt_minus_ref_d_flux",
                    ]
                ]
                .agg(["min", "max"])
                .unstack()
                .items()
            }
            for site, grp in df_t3.groupby("cow_site")
        },
        "project_empirical_benchmarks": {
            "wasp2_ss": wasp2,
            "ndufa6_mediation_geno10_RNA20": med_df[med_df["covariates"] == "geno10_RNA20"].to_dict(orient="records"),
            "trans_mediation_summary": trans_df.to_dict(orient="records"),
            "skip_proportion_scan": skip_df.to_dict(orient="records"),
            "lap3_317skip_baseline_sample": lap3_sum["baseline_100kb_mean_psi317"],
        },
    }
    (RESULTS_DIR / "smdt1_chain_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Saved all Track 1-3 tables and verified summary JSON in {RESULTS_DIR}", flush=True)

if __name__ == "__main__":
    main()
