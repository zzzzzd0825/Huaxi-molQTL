"""Quantify LAP3 constitutive exons, introns, and splice junctions across 732 RNA-seq BAMs."""
import os as _molqtl_os
def _molqtl_env(name: str) -> str:
    val = _molqtl_os.environ.get(name, "").strip()
    if not val:
        raise RuntimeError(f"Missing required environment variable: {name}")
    return val

import collections, concurrent.futures, os
import numpy as np, pandas as pd, pysam

W = f"{_molqtl_env('MOLQTL_WORK_HOME')}/lap3_nmd"

EXONS = [
    ("E1", 37140752, 37140922), ("E2", 37143156, 37143271), ("E3", 37144577, 37144631),
    ("E4", 37145090, 37145195), ("E5", 37146601, 37146760), ("E6", 37148224, 37148388),
    ("E7", 37150912, 37151070), ("E8_skip", 37156736, 37156860), ("E9_skip", 37158002, 37158090),
    ("E10_skip", 37158946, 37159048), ("E11", 37163239, 37163318), ("E12", 37165069, 37165178),
    ("E13", 37165630, 37166191),
]
INTRONS = [
    ("I1", 37140923, 37143155), ("I2", 37143272, 37144576), ("I3", 37144632, 37145089),
    ("I4", 37145196, 37146600), ("I5", 37146761, 37148223), ("I6", 37148389, 37150911),
    ("I7_skip", 37151071, 37156735), ("I8_skip", 37156861, 37158001),
    ("I9_skip", 37158091, 37158945), ("I10_skip", 37159049, 37163238),
    ("I11", 37163319, 37165068), ("I12", 37165179, 37165629),
]

EX_ALL = [(s - 1, e) for _, s, e in EXONS]
EX_CON = [(s - 1, e) for en, s, e in EXONS if "skip" not in en]
EX_UP7 = [(s - 1, e) for en, s, e in EXONS[:7]]
EX_DN3 = [(s - 1, e) for en, s, e in EXONS[10:]]
EX_SKP = [(s - 1, e) for en, s, e in EXONS if "skip" in en]

IN_ALL = [(s - 1, e) for _, s, e in INTRONS]
IN_CON = [(s - 1, e) for iname, s, e in INTRONS if "skip" not in iname]

def ov(blocks, ivs):
    return sum(min(b, ib) - max(a, ia) for a, b in blocks for ia, ib in ivs if b > ia and a < ib)

def count_bam_fc_style(bam_path, apply_dedup_qc=False):
    c = collections.Counter()
    with pysam.AlignmentFile(bam_path, "rb") as f:
        for rd in f.fetch(until_eof=True):
            if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.is_qcfail:
                continue
            if apply_dedup_qc and (rd.is_duplicate or rd.mapping_quality < 20):
                continue
            if rd.has_tag("NH") and rd.get_tag("NH") != 1:
                continue
            blks = rd.get_blocks()
            if not blks:
                continue
            qlen = rd.query_length or sum(b - a for a, b in blks)
            if ov(blks, EX_ALL) == qlen: c["ex_all13"] += 1
            if ov(blks, EX_CON) == qlen: c["ex_constit10"] += 1
            if ov(blks, EX_UP7) == qlen: c["ex_up7"] += 1
            if ov(blks, EX_DN3) == qlen: c["ex_dn3"] += 1
            if ov(blks, EX_SKP) == qlen: c["ex_skip3"] += 1
            if ov(blks, IN_ALL) > 0:     c["in_all12"] += 1
            if ov(blks, IN_CON) > 0:     c["in_constit8"] += 1
    return c

def count_clean_fragments(bam_path):
    fr_blks = collections.defaultdict(list)
    fr_has_n = collections.defaultdict(bool)
    juncs = collections.defaultdict(set)
    with pysam.AlignmentFile(bam_path, "rb") as f:
        for rd in f.fetch(until_eof=True):
            if (rd.is_unmapped or rd.is_secondary or rd.is_supplementary
                    or rd.is_qcfail or rd.is_duplicate or rd.mapping_quality < 20):
                continue
            if rd.has_tag("NH") and rd.get_tag("NH") != 1:
                continue
            qn = rd.query_name
            ct = rd.cigartuples or []
            pos = rd.reference_start
            for k, (op, n) in enumerate(ct):
                if op == 3:
                    fr_has_n[qn] = True
                    if (k > 0 and k + 1 < len(ct) and ct[k - 1][0] in (0, 7, 8)
                            and ct[k + 1][0] in (0, 7, 8) and min(ct[k - 1][1], ct[k + 1][1]) >= 8):
                        juncs[(pos, pos + n)].add(qn)
                if op in (0, 2, 3, 7, 8):
                    pos += n
            fr_blks[qn].extend(rd.get_blocks())

    fc = collections.Counter()
    for qn, blks in fr_blks.items():
        blks.sort()
        merged = []
        for a, b in blks:
            if merged and a <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], b))
            else:
                merged.append((a, b))
        tot_bp = sum(b - a for a, b in merged)
        if tot_bp == 0:
            continue
        if ov(merged, EX_CON) == tot_bp:
            fc["frag_ex_constit10_strict"] += 1
        if ov(merged, EX_CON) > 0 and ov(merged, IN_ALL) == 0 and ov(merged, EX_SKP) == 0:
            fc["frag_ex_constit10_pure_exonic"] += 1
        if ov(merged, EX_SKP) > 0:
            fc["frag_ex_skip3_any"] += 1
        if ov(merged, EX_ALL) > 0 and ov(merged, IN_ALL) == 0:
            fc["frag_ex_all13_pure"] += 1
        if not fr_has_n[qn]:
            if ov(merged, IN_ALL) > 0:
                fc["frag_in_unspliced_all12"] += 1
            if ov(merged, IN_CON) > 0 and ov(merged, [(37151070, 37163238)]) == 0:
                fc["frag_in_unspliced_constit8"] += 1
        if ov(merged, IN_ALL) > 0:
            fc["frag_in_any_all12"] += 1
        if ov(merged, IN_CON) > 0:
            fc["frag_in_any_constit8"] += 1

    fc["j_skip_7_11"] = len(juncs[(37151070, 37163238)])
    fc["j_inc_7_8"] = len(juncs[(37151070, 37156735)])
    fc["j_inc_8_9"] = len(juncs[(37156860, 37158001)])
    fc["j_inc_9_10"] = len(juncs[(37158090, 37158945)])
    fc["j_inc_10_11"] = len(juncs[(37159048, 37163238)])
    return fc

def process_row(row_dict):
    t = row_dict["tissue"]
    lib = row_dict["sample_id"]
    sort_bam = f"{W}/{t}/orig_sort_bam/{lib}.bam"
    clean_bam = f"{W}/{t}/orig_clean_bam/{lib}.bam"
    s_fc = count_bam_fc_style(sort_bam, apply_dedup_qc=False)
    c_fc = count_bam_fc_style(clean_bam, apply_dedup_qc=True)
    fr = count_clean_fragments(clean_bam)
    out = dict(row_dict)
    for k, v in s_fc.items():
        out[f"sort_fc_{k}"] = int(v)
    for k, v in c_fc.items():
        out[f"clean_fc_{k}"] = int(v)
    for k, v in fr.items():
        out[k] = int(v)
    return out

def main():
    frames = [pd.read_csv(f"{W}/upstream_stability/{t}_counts_summary.tsv", sep="\t") for t in ["muscle", "liver"]]
    df = pd.concat(frames, ignore_index=True)
    recs = df.to_dict("records")
    with concurrent.futures.ProcessPoolExecutor(max_workers=48) as pool:
        res = list(pool.map(process_row, recs, chunksize=8))
    out_df = pd.DataFrame(res)
    cnt_cols = [c for c in out_df.columns if c.startswith(("sort_fc_", "clean_fc_", "frag_", "j_"))]
    out_df[cnt_cols] = out_df[cnt_cols].fillna(0).astype(int)

    for t in ["muscle", "liver"]:
        sub = out_df[out_df.tissue.eq(t)]
        dex = np.abs(sub.sort_fc_ex_all13 - sub.orig_exonic_lap3)
        din = np.abs(sub.sort_fc_in_all12 - sub.orig_intronic_lap3)
        rex = np.corrcoef(sub.sort_fc_ex_all13, sub.orig_exonic_lap3)[0, 1]
        rin = np.corrcoef(sub.sort_fc_in_all12, sub.orig_intronic_lap3)[0, 1]
        print(f"[{t} n={len(sub)}] exonic exact_match={(dex==0).sum()}/{len(sub)} max|diff|={dex.max()} r={rex:.8f} | intronic exact_match={(din==0).sum()}/{len(sub)} max|diff|={din.max()} r={rin:.8f}")

    out_path = f"{W}/ws1_lap3_732_counts.tsv"
    out_df.to_csv(out_path, sep="\t", index=False)
    print(f"Saved {len(out_df)} rows to {out_path}")

if __name__ == "__main__":
    main()
