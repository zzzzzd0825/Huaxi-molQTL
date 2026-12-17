"""Score 16,384-bp native ARS-UCD1.2 bovine single-cell ATAC perturbations with AlphaGenome 2."""
from __future__ import annotations

import gzip
import importlib.resources
import json
import os
import random
import re
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import grpc
import numpy as np
import pandas as pd
from alphagenome.models.v2 import dna_client
from dotenv import load_dotenv

ROOT_DIR = Path(r"/path/to/huaxi-molqtl")
BASE_DIR = ROOT_DIR / "outputs" / "alphagenome2"
INPUTS_DIR = BASE_DIR / "inputs"
RESULTS_DIR = BASE_DIR / "results"
CKPT_DIR = RESULTS_DIR / "checkpoints_armB"

CONDITIONS_PATH = RESULTS_DIR / "selected_cell_conditions.tsv"
GENE_COORDS_PATH = INPUTS_DIR / "bovine_gene_coords.tsv"
WS3_PATH = (
    ROOT_DIR
    / "outputs"
    / "lap3_nmd"
    / "tables"
    / "ws3_lap3_variant_7omics_attribution.tsv"
)
LOCAL_CHR5_FA = (
    ROOT_DIR
    / "outputs"
    / "smdt1_spliceai"
    / "region_chr5_112940001_113140000.fa"
)
LOCAL_CHR6_GZ = (
    ROOT_DIR
    / "outputs"
    / "lap3_sequence_analysis"
    / "bosTau9_chr6_37000000_38000000.txt.gz"
)
ENV_PATH = Path.home() / ".env"

SEQ_LEN = dna_client.SEQUENCE_LENGTH_16KB

WINDOWS: dict[str, dict[str, Any]] = {
    "W1_SMDT1": {"chrom": "chr5", "start0": 113031000, "end0": 113031000 + SEQ_LEN},
    "W2_LAP3_Prom_I7": {"chrom": "chr6", "start0": 37138000, "end0": 37138000 + SEQ_LEN},
    "W3_LAP3_PPT_Enh": {"chrom": "chr6", "start0": 37156500, "end0": 37156500 + SEQ_LEN},
    "W4_LAP3_stQTL": {"chrom": "chr6", "start0": 37174898, "end0": 37174898 + SEQ_LEN},
    "W5_NCAPG": {"chrom": "chr6", "start0": 37318755, "end0": 37318755 + SEQ_LEN},
}

PERTURBATIONS: list[dict[str, Any]] = [
    {
        "contrast_id": "SMDT1_113032731_G_C",
        "window_id": "W1_SMDT1",
        "locus": "SMDT1",
        "target_gene": "SMDT1",
        "chrom": "chr5",
        "positions1": [113032731],
        "tested_ref": "G",
        "tested_alt": "C",
        "role": "SMDT1 upstream (-8.2 kb)",
        "ref_edits": {},
        "alt_edits": {113032731: "C"},
    },
    {
        "contrast_id": "SMDT1_113043067_G_A",
        "window_id": "W1_SMDT1",
        "locus": "SMDT1",
        "target_gene": "SMDT1",
        "chrom": "chr5",
        "positions1": [113043067],
        "tested_ref": "G",
        "tested_alt": "A",
        "role": "SMDT1 E2 sQTL lead (P=6.83e-22)",
        "ref_edits": {},
        "alt_edits": {113043067: "A"},
    },
    {
        "contrast_id": "LAP3_37140287_T_C",
        "window_id": "W2_LAP3_Prom_I7",
        "locus": "LAP3",
        "target_gene": "LAP3",
        "chrom": "chr6",
        "positions1": [37140287],
        "tested_ref": "T",
        "tested_alt": "C",
        "role": "LAP3 -465 bp promoter (ABC=1.00)",
        "ref_edits": {},
        "alt_edits": {37140287: "C"},
    },
    {
        "contrast_id": "LAP3_37151618_A_G",
        "window_id": "W2_LAP3_Prom_I7",
        "locus": "LAP3",
        "target_gene": "LAP3",
        "chrom": "chr6",
        "positions1": [37151618],
        "tested_ref": "A",
        "tested_alt": "G",
        "role": "LAP3 Orig eQTL lead (I7)",
        "ref_edits": {},
        "alt_edits": {37151618: "G"},
    },
    {
        "contrast_id": "LAP3_37159844_G_C",
        "window_id": "W3_LAP3_PPT_Enh",
        "locus": "LAP3",
        "target_gene": "LAP3",
        "chrom": "chr6",
        "positions1": [37159844],
        "tested_ref": "G",
        "tested_alt": "C",
        "role": "LAP3 exonQTL lead (I10; ortholog bridge)",
        "ref_edits": {},
        "alt_edits": {37159844: "C"},
    },
    {
        "contrast_id": "LAP3_37163223_C_G",
        "window_id": "W3_LAP3_PPT_Enh",
        "locus": "LAP3",
        "target_gene": "LAP3",
        "chrom": "chr6",
        "positions1": [37163223],
        "tested_ref": "C",
        "tested_alt": "G",
        "role": "LAP3 E11 -16 bp PPT SNV",
        "ref_edits": {},
        "alt_edits": {37163223: "G"},
    },
    {
        "contrast_id": "LAP3_37163224_A_G",
        "window_id": "W3_LAP3_PPT_Enh",
        "locus": "LAP3",
        "target_gene": "LAP3",
        "chrom": "chr6",
        "positions1": [37163224],
        "tested_ref": "A",
        "tested_alt": "G",
        "role": "LAP3 E11 -15 bp PPT SNV",
        "ref_edits": {},
        "alt_edits": {37163224: "G"},
    },
    {
        "contrast_id": "LAP3_37163223_24_CA_GG",
        "window_id": "W3_LAP3_PPT_Enh",
        "locus": "LAP3",
        "target_gene": "LAP3",
        "chrom": "chr6",
        "positions1": [37163223, 37163224],
        "tested_ref": "CA",
        "tested_alt": "GG",
        "role": "LAP3 E11 -16/-15 bp compound PPT",
        "ref_edits": {},
        "alt_edits": {37163223: "G", 37163224: "G"},
    },
    {
        "contrast_id": "LAP3_37166897_G_A",
        "window_id": "W3_LAP3_PPT_Enh",
        "locus": "LAP3",
        "target_gene": "LAP3",
        "chrom": "chr6",
        "positions1": [37166897],
        "tested_ref": "G",
        "tested_alt": "A",
        "role": "LAP3 sQTL WASP2 anchor (+706 bp)",
        "ref_edits": {},
        "alt_edits": {37166897: "A"},
    },
    {
        "contrast_id": "LAP3_37168746_C_T",
        "window_id": "W3_LAP3_PPT_Enh",
        "locus": "LAP3/MED28",
        "target_gene": "LAP3",
        "chrom": "chr6",
        "positions1": [37168746],
        "tested_ref": "C",
        "tested_alt": "T",
        "role": "LAP3 ABC / MED28 promoter CRE",
        "ref_edits": {},
        "alt_edits": {37168746: "T"},
    },
    {
        "contrast_id": "LAP3_37183090_G_A",
        "window_id": "W4_LAP3_stQTL",
        "locus": "LAP3",
        "target_gene": "LAP3",
        "chrom": "chr6",
        "positions1": [37183090],
        "tested_ref": "G",
        "tested_alt": "A",
        "role": "LAP3 Orig stQTL lead (+16.9 kb)",
        "ref_edits": {},
        "alt_edits": {37183090: "A"},
    },
    {
        "contrast_id": "NCAPG_37326947_G_A",
        "window_id": "W5_NCAPG",
        "locus": "NCAPG",
        "target_gene": "NCAPG",
        "chrom": "chr6",
        "positions1": [37326947],
        "tested_ref": "G",
        "tested_alt": "A",
        "role": "NCAPG eQTL lead (bosTau9=A; ortholog bridge)",
        "ref_edits": {37326947: "G"},
        "alt_edits": {37326947: "A"},
    },
]

REQUESTED_OUTPUTS = [
    dna_client.OutputType.SC_ATAC,
    dna_client.OutputType.ATAC,
    dna_client.OutputType.RNA_SEQ,
    dna_client.OutputType.CAGE,
    dna_client.OutputType.SPLICE_SITES,
    dna_client.OutputType.SPLICE_SITE_USAGE,
    dna_client.OutputType.METHYLATION,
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

def fetch_ucsc_region(chrom: str, start0: int, end0: int, cache_path: Path) -> tuple[str, str]:
    if cache_path.exists() and cache_path.stat().st_size > 1000:
        text = cache_path.read_text(encoding="utf-8").strip().upper()
        if len(text) == end0 - start0:
            return text, "ucsc_cached"

    url = (
        f"https://api.genome.ucsc.edu/getData/sequence"
        f"?genome=bosTau9;chrom={chrom};start={start0};end={end0}"
    )
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            payload = json.loads(resp.read().decode("utf-8"))
        dna = str(payload["dna"]).upper()
        if len(dna) != end0 - start0:
            raise ValueError(f"Expected {end0 - start0} bp, got {len(dna)}")
        cache_path.write_text(dna, encoding="utf-8")
        return dna, "ucsc_live"
    except Exception as exc:
        print(f"WARNING UCSC fetch failed for {chrom}:{start0}-{end0}: {exc}", flush=True)
        return "", "failed"

def load_local_sequences() -> tuple[tuple[int, str], tuple[int, str]]:
    chr5_lines = [
        line.strip()
        for line in LOCAL_CHR5_FA.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith(">")
    ]
    chr5_seq = "".join(chr5_lines).upper()
    assert len(chr5_seq) == 200000

    chr6_seq = gzip.open(LOCAL_CHR6_GZ, "rt", encoding="utf-8").read().strip().upper()
    assert len(chr6_seq) == 1000000
    return (112940000, chr5_seq), (37000000, chr6_seq)

def verify_and_build_sequences() -> tuple[dict[str, dict[str, Any]], dict[str, str]]:
    INPUTS_DIR.mkdir(parents=True, exist_ok=True)
    (chr5_local_s0, chr5_local), (chr6_local_s0, chr6_local) = load_local_sequences()

    ucsc5_s0, ucsc5_e0 = 113025000, 113055000
    ucsc5_seq, src5 = fetch_ucsc_region("chr5", ucsc5_s0, ucsc5_e0, INPUTS_DIR / "bosTau9_chr5_113025000_113055000.txt")
    if ucsc5_seq:
        ov_s = max(ucsc5_s0, chr5_local_s0)
        ov_e = min(ucsc5_e0, chr5_local_s0 + len(chr5_local))
        s_u = ucsc5_seq[ov_s - ucsc5_s0 : ov_e - ucsc5_s0]
        s_l = chr5_local[ov_s - chr5_local_s0 : ov_e - chr5_local_s0]
        assert s_u == s_l, "Mismatch between UCSC and local chr5 bosTau9 sequence!"
        print(f"Verified 100% chr5 identity ({ov_e - ov_s} bp, source={src5})", flush=True)
        chr5_base_s0, chr5_base = ucsc5_s0, ucsc5_seq
    else:
        chr5_base_s0, chr5_base = chr5_local_s0, chr5_local

    ucsc6_s0, ucsc6_e0 = 37130000, 37345000
    ucsc6_seq, src6 = fetch_ucsc_region("chr6", ucsc6_s0, ucsc6_e0, INPUTS_DIR / "bosTau9_chr6_37130000_37345000.txt")
    if ucsc6_seq:
        ov_s = max(ucsc6_s0, chr6_local_s0)
        ov_e = min(ucsc6_e0, chr6_local_s0 + len(chr6_local))
        s_u = ucsc6_seq[ov_s - ucsc6_s0 : ov_e - ucsc6_s0]
        s_l = chr6_local[ov_s - chr6_local_s0 : ov_e - chr6_local_s0]
        assert s_u == s_l, "Mismatch between UCSC and local chr6 bosTau9 sequence!"
        print(f"Verified 100% chr6 identity ({ov_e - ov_s} bp, source={src6})", flush=True)
        chr6_base_s0, chr6_base = ucsc6_s0, ucsc6_seq
    else:
        chr6_base_s0, chr6_base = chr6_local_s0, chr6_local

    ws3 = pd.read_csv(WS3_PATH, sep="\t").set_index("pos")

    win_seqs: dict[str, dict[str, Any]] = {}
    for wid, w in WINDOWS.items():
        if w["chrom"] == "chr5":
            off = w["start0"] - chr5_base_s0
            wseq = chr5_base[off : off + SEQ_LEN]
        else:
            off = w["start0"] - chr6_base_s0
            wseq = chr6_base[off : off + SEQ_LEN]
        assert len(wseq) == SEQ_LEN, f"{wid} length {len(wseq)} != {SEQ_LEN}"
        win_seqs[wid] = {**w, "ref_seq": wseq}

    unique_seqs: dict[str, str] = {}
    seq_to_id: dict[str, str] = {}

    def register_seq(seq_id: str, seq: str) -> str:
        if seq in seq_to_id:
            return seq_to_id[seq]
        unique_seqs[seq_id] = seq
        seq_to_id[seq] = seq_id
        return seq_id

    for wid, w in win_seqs.items():
        w["native_seq_id"] = register_seq(f"{wid}__NATIVE_REF", w["ref_seq"])

    for p in PERTURBATIONS:
        w = win_seqs[p["window_id"]]
        s0 = w["start0"]
        ref_seq_str = w["ref_seq"]

        observed_bases = "".join(ref_seq_str[pos1 - 1 - s0] for pos1 in p["positions1"])
        p["bosTau9_base"] = observed_bases

        if p["chrom"] == "chr6" and len(p["positions1"]) == 1:
            pos1 = p["positions1"][0]
            ws3_row = ws3.loc[pos1]
            assert str(ws3_row["ref"]) == p["tested_ref"], f"ws3 ref mismatch at {pos1}"
            assert str(ws3_row["alt"]) == p["tested_alt"], f"ws3 alt mismatch at {pos1}"
            p["af_muscle"] = float(ws3_row["af_muscle"])
        elif p["chrom"] == "chr6" and len(p["positions1"]) == 2:
            p["af_muscle"] = float(ws3.loc[p["positions1"][0], "af_muscle"])
        else:
            p["af_muscle"] = np.nan

        if observed_bases != p["tested_ref"]:
            print(
                f"  Orientation note {p['contrast_id']}: bosTau9={observed_bases}, ws3_ref={p['tested_ref']}, ws3_alt={p['tested_alt']}",
                flush=True,
            )

        def apply_edits(base_str: str, edits: dict[int, str]) -> str:
            chars = list(base_str)
            for pos1, nt in edits.items():
                idx = pos1 - 1 - s0
                assert 0 <= idx < SEQ_LEN
                chars[idx] = nt
            return "".join(chars)

        ref_variant_seq = apply_edits(ref_seq_str, p["ref_edits"])
        alt_variant_seq = apply_edits(ref_seq_str, p["alt_edits"])
        assert ref_variant_seq != alt_variant_seq, f"Identical ref/alt seq for {p['contrast_id']}"

        p["ref_seq_id"] = register_seq(f"{p['contrast_id']}__REF", ref_variant_seq)
        p["alt_seq_id"] = register_seq(f"{p['contrast_id']}__ALT", alt_variant_seq)

    print(
        f"Prepared {len(PERTURBATIONS)} perturbations -> {len(unique_seqs)} unique 16 KB sequences",
        flush=True,
    )
    return win_seqs, unique_seqs

def predict_seq_cached(
    api_key: str,
    seq_id: str,
    sequence: str,
    condition: str,
) -> Path:
    out_npz = CKPT_DIR / f"{seq_id}__{safe_filename(condition)}.npz"
    meta_json = CKPT_DIR / f"meta__{safe_filename(condition)}.json"
    if out_npz.exists() and out_npz.stat().st_size > 1000 and meta_json.exists():
        return out_npz

    client = make_client(api_key, rpc_timeout_sec=120)
    last_err = ""
    for attempt in range(4):
        try:
            out = client.predict_sequence(
                sequence=sequence,
                organism=dna_client.Organism.HOMO_SAPIENS,
                requested_outputs=REQUESTED_OUTPUTS,
                condition=condition,
            )
            arrays: dict[str, np.ndarray] = {}
            meta_dict: dict[str, Any] = {}
            for ot in REQUESTED_OUTPUTS:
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

    raise RuntimeError(f"Failed predict_sequence ({seq_id}, {condition}): {last_err}")

def slice_window_mask(start0: int, pos_list1: list[int], half_width: int) -> slice:
    mid = int(round(np.mean(pos_list1))) - 1 - start0
    lo = max(0, mid - half_width)
    hi = min(SEQ_LEN, mid + half_width + 1)
    return slice(lo, hi)

def exon_mask_for_gene(
    gene_coords: pd.DataFrame,
    gene_name: str,
    start0: int,
    end0: int,
    exon_numbers: list[int] | None = None,
) -> np.ndarray:
    sub = gene_coords[(gene_coords["gene_name"] == gene_name) & (gene_coords["feature"] == "exon")].copy()
    sub = sub.sort_values("start1").reset_index(drop=True)
    if exon_numbers is not None:
        sub = sub.iloc[[i - 1 for i in exon_numbers if 1 <= i <= len(sub)]]
    mask = np.zeros(SEQ_LEN, dtype=bool)
    for _, r in sub.iterrows():
        s0 = max(start0, int(r["start1"]) - 1)
        e0 = min(end0, int(r["end1"]))
        if e0 > s0:
            mask[s0 - start0 : e0 - start0] = True
    return mask

def lfc(alt_val: float, ref_val: float, eps: float = 1e-4) -> float:
    return float(np.log2((max(float(alt_val), 0.0) + eps) / (max(float(ref_val), 0.0) + eps)))

def extract_all_deltas(
    win_seqs: dict[str, dict[str, Any]],
    unique_seqs: dict[str, str],
    core_conds: pd.DataFrame,
    gene_coords: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[str, np.ndarray]]:
    meta_cache: dict[str, dict[str, Any]] = {}
    for _, c in core_conds.iterrows():
        cond = str(c["condition"])
        mpath = CKPT_DIR / f"meta__{safe_filename(cond)}.json"
        meta_cache[cond] = json.loads(mpath.read_text(encoding="utf-8"))

    rows: list[dict[str, Any]] = []
    focal_tracks: dict[str, np.ndarray] = {}

    for p in PERTURBATIONS:
        wid = p["window_id"]
        w = win_seqs[wid]
        start0, end0 = w["start0"], w["end0"]
        sl250 = slice_window_mask(start0, p["positions1"], 250)
        sl600 = slice_window_mask(start0, p["positions1"], 600)

        target_gene = p["target_gene"]
        t_mask = exon_mask_for_gene(gene_coords, target_gene, start0, end0)
        med28_mask = (
            exon_mask_for_gene(gene_coords, "MED28", start0, end0)
            if wid == "W3_LAP3_PPT_Enh"
            else np.zeros(SEQ_LEN, dtype=bool)
        )
        lap3_e11_mask = exon_mask_for_gene(gene_coords, "LAP3", start0, end0, [11]) if wid == "W3_LAP3_PPT_Enh" else np.zeros(SEQ_LEN, dtype=bool)
        lap3_flank_mask = exon_mask_for_gene(gene_coords, "LAP3", start0, end0, [10, 12]) if wid == "W3_LAP3_PPT_Enh" else np.zeros(SEQ_LEN, dtype=bool)
        smdt1_e2_mask = exon_mask_for_gene(gene_coords, "SMDT1", start0, end0, [2]) if wid == "W1_SMDT1" else np.zeros(SEQ_LEN, dtype=bool)

        for _, c in core_conds.iterrows():
            cond = str(c["condition"])
            csafe = safe_filename(cond)
            ref_npz = np.load(CKPT_DIR / f"{p['ref_seq_id']}__{csafe}.npz")
            alt_npz = np.load(CKPT_DIR / f"{p['alt_seq_id']}__{csafe}.npz")
            meta = meta_cache[cond]

            rna_strands = np.array(meta["rna_seq"]["strand"])
            rna_plus = np.where((rna_strands == "+") | (rna_strands == "."))[0]
            if len(rna_plus) == 0:
                rna_plus = np.arange(len(rna_strands))

            ss_names = meta["splice_sites"]["name"]
            ss_strands = meta["splice_sites"]["strand"]
            donor_pos_idx = [i for i, (n, st) in enumerate(zip(ss_names, ss_strands)) if "donor" in n and st == "+"]
            acc_pos_idx = [i for i, (n, st) in enumerate(zip(ss_names, ss_strands)) if "acceptor" in n and st == "+"]

            su_strands = np.array(meta["splice_site_usage"]["strand"])
            su_plus = np.where(su_strands == "+")[0]
            if len(su_plus) == 0:
                su_plus = np.arange(len(su_strands))

            meth_names = meta["methylation"]["name"]
            wgbs_idx = [i for i, n in enumerate(meth_names) if "WGBS" in n]
            snmc_idx = [i for i, n in enumerate(meth_names) if "snmC" in n]

            scatac_names = meta["sc_atac"]["name"]
            tenx_idx = [i for i, n in enumerate(scatac_names) if "10X" in n]

            ref_scatac = ref_npz["sc_atac"]
            alt_scatac = alt_npz["sc_atac"]
            sc_lfc_501 = lfc(alt_scatac[sl250, :].mean(), ref_scatac[sl250, :].mean())
            sc_lfc_1201 = lfc(alt_scatac[sl600, :].mean(), ref_scatac[sl600, :].mean())
            sc_diff_501 = float((alt_scatac[sl250, :] - ref_scatac[sl250, :]).mean())
            sc_10x_lfc_501 = (
                lfc(alt_scatac[sl250, :][:, tenx_idx].mean(), ref_scatac[sl250, :][:, tenx_idx].mean())
                if tenx_idx
                else np.nan
            )

            atac_lfc_501 = lfc(alt_npz["atac"][sl250, :].mean(), ref_npz["atac"][sl250, :].mean())
            cage_lfc_501 = lfc(alt_npz["cage"][sl250, :].mean(), ref_npz["cage"][sl250, :].mean())

            ref_meth = ref_npz["methylation"]
            alt_meth = alt_npz["methylation"]
            wgbs_diff_501 = (
                float((alt_meth[sl250, :][:, wgbs_idx] - ref_meth[sl250, :][:, wgbs_idx]).mean())
                if wgbs_idx
                else np.nan
            )
            snmc_diff_501 = (
                float((alt_meth[sl250, :][:, snmc_idx] - ref_meth[sl250, :][:, snmc_idx]).mean())
                if snmc_idx
                else np.nan
            )
            snmc_max_abs_501 = (
                float(np.max(np.abs(alt_meth[sl250, :][:, snmc_idx] - ref_meth[sl250, :][:, snmc_idx])))
                if snmc_idx
                else np.nan
            )

            ref_ss = ref_npz["splice_sites"]
            alt_ss = alt_npz["splice_sites"]
            donor_diff_arr = (alt_ss[:, donor_pos_idx[0]] - ref_ss[:, donor_pos_idx[0]]) if donor_pos_idx else np.zeros(SEQ_LEN)
            acc_diff_arr = (alt_ss[:, acc_pos_idx[0]] - ref_ss[:, acc_pos_idx[0]]) if acc_pos_idx else np.zeros(SEQ_LEN)

            donor_max_abs = float(np.max(np.abs(donor_diff_arr)))
            acc_max_abs = float(np.max(np.abs(acc_diff_arr)))
            acc_signed_max = float(acc_diff_arr[int(np.argmax(np.abs(acc_diff_arr)))])

            su_diff_arr = (alt_npz["splice_site_usage"][:, su_plus] - ref_npz["splice_site_usage"][:, su_plus]).mean(axis=1)
            su_max_abs = float(np.max(np.abs(su_diff_arr)))
            su_signed_max = float(su_diff_arr[int(np.argmax(np.abs(su_diff_arr)))])

            exact_acc_delta = np.nan
            exact_donor_delta = np.nan
            exact_usage_delta = np.nan
            if wid == "W3_LAP3_PPT_Enh":
                e11_acc_idx = 37163239 - 1 - start0
                e11_don_idx = 37163318 - 1 - start0
                exact_acc_delta = float(acc_diff_arr[e11_acc_idx - 2 : e11_acc_idx + 3].sum())
                exact_donor_delta = float(donor_diff_arr[e11_don_idx - 2 : e11_don_idx + 3].sum())
                exact_usage_delta = float(su_diff_arr[e11_acc_idx - 2 : e11_acc_idx + 3].mean())
            elif wid == "W1_SMDT1":
                e2_acc_idx = 113042975 - 1 - start0
                e2_don_idx = 113043115 - 1 - start0
                exact_acc_delta = float(acc_diff_arr[e2_acc_idx - 2 : e2_acc_idx + 3].sum())
                exact_donor_delta = float(donor_diff_arr[e2_don_idx - 2 : e2_don_idx + 3].sum())
                exact_usage_delta = float(su_diff_arr[e2_don_idx - 2 : e2_don_idx + 3].mean())

            ref_rna = ref_npz["rna_seq"][:, rna_plus].mean(axis=1)
            alt_rna = alt_npz["rna_seq"][:, rna_plus].mean(axis=1)

            target_rna_lfc = (
                lfc(alt_rna[t_mask].mean(), ref_rna[t_mask].mean()) if t_mask.any() else np.nan
            )
            target_rna_diff = (
                float((alt_rna[t_mask] - ref_rna[t_mask]).mean()) if t_mask.any() else np.nan
            )
            med28_rna_lfc = (
                lfc(alt_rna[med28_mask].mean(), ref_rna[med28_mask].mean())
                if med28_mask.any()
                else np.nan
            )

            e11_psi_lfc = np.nan
            if lap3_e11_mask.any() and lap3_flank_mask.any():
                r_ratio = (ref_rna[lap3_e11_mask].mean() + 1e-4) / (ref_rna[lap3_flank_mask].mean() + 1e-4)
                a_ratio = (alt_rna[lap3_e11_mask].mean() + 1e-4) / (alt_rna[lap3_flank_mask].mean() + 1e-4)
                e11_psi_lfc = float(np.log2(a_ratio / r_ratio))

            smdt1_e2_lfc = (
                lfc(alt_rna[smdt1_e2_mask].mean(), ref_rna[smdt1_e2_mask].mean())
                if smdt1_e2_mask.any()
                else np.nan
            )

            rows.append(
                {
                    "contrast_id": p["contrast_id"],
                    "window_id": wid,
                    "locus": p["locus"],
                    "target_gene": target_gene,
                    "chrom": p["chrom"],
                    "pos1": ",".join(str(x) for x in p["positions1"]),
                    "bosTau9_base": p["bosTau9_base"],
                    "tested_ref": p["tested_ref"],
                    "tested_alt": p["tested_alt"],
                    "af_muscle": p["af_muscle"],
                    "role": p["role"],
                    "condition": cond,
                    "short_label": str(c["short_label"]),
                    "display_order": int(c["display_order"]),
                    "sc_atac_lfc_501bp": sc_lfc_501,
                    "sc_atac_10x_lfc_501bp": sc_10x_lfc_501,
                    "sc_atac_lfc_1201bp": sc_lfc_1201,
                    "sc_atac_diff_mean_501bp": sc_diff_501,
                    "atac_lfc_501bp": atac_lfc_501,
                    "cage_lfc_501bp": cage_lfc_501,
                    "meth_wgbs_diff_501bp": wgbs_diff_501,
                    "meth_snmc_diff_501bp": snmc_diff_501,
                    "meth_snmc_max_abs_501bp": snmc_max_abs_501,
                    "splice_donor_max_abs": donor_max_abs,
                    "splice_acceptor_max_abs": acc_max_abs,
                    "splice_acceptor_signed_max": acc_signed_max,
                    "splice_usage_max_abs": su_max_abs,
                    "splice_usage_signed_max": su_signed_max,
                    "exact_target_acceptor_delta": exact_acc_delta,
                    "exact_target_donor_delta": exact_donor_delta,
                    "exact_target_usage_delta": exact_usage_delta,
                    "target_exonic_rna_lfc": target_rna_lfc,
                    "target_exonic_rna_diff": target_rna_diff,
                    "med28_exonic_rna_lfc": med28_rna_lfc,
                    "lap3_e11_rel_flank_lfc": e11_psi_lfc,
                    "smdt1_e2_rna_lfc": smdt1_e2_lfc,
                }
            )

            key_prefix = f"{p['contrast_id']}__{csafe}"
            if p["contrast_id"] in {
                "LAP3_37140287_T_C",
                "LAP3_37163223_C_G",
                "LAP3_37163224_A_G",
                "LAP3_37163223_24_CA_GG",
                "LAP3_37168746_C_T",
                "SMDT1_113043067_G_A",
                "SMDT1_113032731_G_C",
            }:
                focal_tracks[f"{key_prefix}__sc_atac_ref"] = ref_scatac.mean(axis=1).astype(np.float32)
                focal_tracks[f"{key_prefix}__sc_atac_alt"] = alt_scatac.mean(axis=1).astype(np.float32)
                focal_tracks[f"{key_prefix}__rna_ref"] = ref_rna.astype(np.float32)
                focal_tracks[f"{key_prefix}__rna_alt"] = alt_rna.astype(np.float32)
                focal_tracks[f"{key_prefix}__acc_ref"] = (ref_ss[:, acc_pos_idx[0]] if acc_pos_idx else np.zeros(SEQ_LEN)).astype(np.float32)
                focal_tracks[f"{key_prefix}__acc_alt"] = (alt_ss[:, acc_pos_idx[0]] if acc_pos_idx else np.zeros(SEQ_LEN)).astype(np.float32)
                focal_tracks[f"{key_prefix}__don_ref"] = (ref_ss[:, donor_pos_idx[0]] if donor_pos_idx else np.zeros(SEQ_LEN)).astype(np.float32)
                focal_tracks[f"{key_prefix}__don_alt"] = (alt_ss[:, donor_pos_idx[0]] if donor_pos_idx else np.zeros(SEQ_LEN)).astype(np.float32)
                focal_tracks[f"{key_prefix}__su_ref"] = ref_npz["splice_site_usage"][:, su_plus].mean(axis=1).astype(np.float32)
                focal_tracks[f"{key_prefix}__su_alt"] = alt_npz["splice_site_usage"][:, su_plus].mean(axis=1).astype(np.float32)
                if snmc_idx:
                    focal_tracks[f"{key_prefix}__snmc_ref"] = ref_meth[:, snmc_idx[0]].astype(np.float32)
                    focal_tracks[f"{key_prefix}__snmc_alt"] = alt_meth[:, snmc_idx[0]].astype(np.float32)

    return pd.DataFrame(rows), focal_tracks

def main() -> int:
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    load_dotenv(ENV_PATH, override=False)
    api_key = os.environ.get("ALPHAGENOME_API_KEY", "").strip()
    if not api_key:
        raise RuntimeError(f"ALPHAGENOME_API_KEY missing from env or {ENV_PATH}")

    cond_df = pd.read_csv(CONDITIONS_PATH, sep="\t")
    core_conds = cond_df[cond_df["armB_core6"].astype(str).str.lower() == "true"].copy()
    gene_coords = pd.read_csv(GENE_COORDS_PATH, sep="\t")

    win_seqs, unique_seqs = verify_and_build_sequences()

    tasks = [
        (seq_id, seq, str(c["condition"]))
        for seq_id, seq in unique_seqs.items()
        for _, c in core_conds.iterrows()
    ]
    print(
        f"bovine native sequence scoring: {len(unique_seqs)} unique 16 KB sequences x {len(core_conds)} core conditions = {len(tasks)} RPCs",
        flush=True,
    )

    t0 = time.time()
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = {
            pool.submit(predict_seq_cached, api_key, sid, seq, cond): (sid, cond)
            for sid, seq, cond in tasks
        }
        for i, fut in enumerate(as_completed(futures), start=1):
            sid, cond = futures[fut]
            fut.result()
            if i % 12 == 0 or i == len(futures):
                print(
                    f"  Progress {i}/{len(futures)} ({time.time()-t0:.1f}s) latest={sid}@{cond}",
                    flush=True,
                )

    deltas_df, focal_tracks = extract_all_deltas(win_seqs, unique_seqs, core_conds, gene_coords)
    out_tsv = RESULTS_DIR / "armB_bovine_native_cell_deltas.tsv"
    deltas_df.to_csv(out_tsv, sep="\t", index=False)

    out_npz = RESULTS_DIR / "armB_tracks_detail.npz"
    np.savez_compressed(out_npz, **focal_tracks)

    (RESULTS_DIR / "armB_windows.json").write_text(
        json.dumps(
            {
                k: {"chrom": v["chrom"], "start0": v["start0"], "end0": v["end0"]}
                for k, v in WINDOWS.items()
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    complete = {
        "completed_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "alphagenome_sdk_version": "2.0.0",
        "armB_sequence_length": SEQ_LEN,
        "armB_unique_sequences": len(unique_seqs),
        "armB_core_conditions": core_conds["condition"].tolist(),
        "armB_contrasts_evaluated": len(PERTURBATIONS),
        "armB_rows": int(len(deltas_df)),
        "elapsed_seconds": round(time.time() - t0, 2),
    }
    (RESULTS_DIR / "COMPLETE.json").write_text(json.dumps(complete, indent=2), encoding="utf-8")
    print(f"bovine native sequence scoring complete in {time.time()-t0:.1f}s | rows={len(deltas_df)}", flush=True)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
