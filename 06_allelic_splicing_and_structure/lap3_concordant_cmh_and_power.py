"""Run DNA-RNA concordant Cochran-Mantel-Haenszel allelic tests and power analysis at LAP3."""
import os as _molqtl_os
def _molqtl_env(name: str) -> str:
    val = _molqtl_os.environ.get(name, "").strip()
    if not val:
        raise RuntimeError(f"Missing required environment variable: {name}")
    return val

import collections, concurrent.futures, json, math, subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import pysam
from scipy import stats
from statsmodels.stats.contingency_tables import StratifiedTable

W = Path(f"{_molqtl_env('MOLQTL_WORK_HOME')}/lap3_nmd")
OUT = W / "tables"
OUT.mkdir(parents=True, exist_ok=True)
BT = _molqtl_os.environ.get("HUAXI_BCFTOOLS_BIN", f"{_molqtl_os.environ.get('HUAXI_WASP2_ENV', '/path/to/conda/envs/huaxi_wasp2')}/bin/bcftools")

EXONS = [
    ("E1", 37140752, 37140922),
    ("E2", 37143156, 37143271),
    ("E3", 37144577, 37144631),
    ("E4", 37145090, 37145195),
    ("E5", 37146601, 37146760),
    ("E6", 37148224, 37148388),
    ("E7", 37150912, 37151070),
    ("E8", 37156736, 37156860),
    ("E9", 37158002, 37158090),
    ("E10", 37158946, 37159048),
    ("E11", 37163239, 37163318),
    ("E12", 37165069, 37165178),
    ("E13", 37165630, 37166191),
]
CANON_INTRONS = [(EXONS[i][2], EXONS[i + 1][1] - 1) for i in range(12)]
SKIP_E7_E11 = (37151070, 37163238)
CASSETTE_INC_JUNC = {
    (37151070, 37156735),
    (37156860, 37158001),
    (37158090, 37158945),
    (37159048, 37163238),
}
CONSTIT_JUNC = set(CANON_INTRONS) - CASSETTE_INC_JUNC
UPSTREAM_EXONS = [(s, e) for _, s, e in EXONS[:7]]
DOWNSTREAM_EXONS = [(s, e) for _, s, e in EXONS[10:]]
SKIPPED_EXONS = [(s, e) for _, s, e in EXONS[7:10]]
EXON_MARKER_POS = [37146656, 37150972, 37165152, 37165831, 37165836, 37166028, 37166157]
ANCHORS = [37166897, 37159778, 37183090]

def classify_pos(pos: int):
    for nm, s, e in EXONS:
        if s <= pos <= e:
            if nm in ("E8", "E9", "E10"):
                return f"exon_{nm}_skipped317", "Skipped3"
            elif nm in ("E1", "E2", "E3", "E4", "E5", "E6", "E7"):
                return f"exon_{nm}_constit_up", "Constit_Up"
            else:
                return f"exon_{nm}_constit_down", "Constit_Down"
    if 37140752 <= pos <= 37166191:
        for i in range(12):
            is_, ie_ = EXONS[i][2] + 1, EXONS[i + 1][1] - 1
            if is_ <= pos <= ie_:
                inm = f"I{i+1}"
                if i in (6, 7, 8, 9):
                    return f"intron_{inm}_cassette", "Intron_Cassette"
                return f"intron_{inm}_constit8", "Intron_Constit8"
    return "cis_flank", "Cis_Flank"

def load_tissue_vcf(tissue: str):
    d = W / tissue
    vcf = d / "lap3_cis.phased.vcf.gz"
    chips = subprocess.check_output([BT, "query", "-l", str(vcf)], text=True).splitlines()
    raw = subprocess.check_output(
        [BT, "query", "-r", "6:37140700-37185000", "-f", "%POS\t%REF\t%ALT[\t%GT]\n", str(vcf)],
        text=True,
    ).splitlines()
    chip_to_lib = {}
    for line in (d / "dna2rna.txt").read_text().splitlines():
        if line.strip():
            p = line.split()
            chip_to_lib[p[0]] = p[1].rsplit("/", 1)[1].replace(".sort.bam", "")
    snps = {}
    for line in raw:
        c = line.split("\t")
        pos, ref, alt = int(c[0]), c[1], c[2]
        if len(ref) == 1 and len(alt) == 1 and "," not in alt:
            snps[pos] = (ref, alt, c[3:])
    return chips, chip_to_lib, snps

def scan_orig_for_snp_qc(args):
    tissue, lib, chip, si, body_snps_meta = args
    bam = pysam.AlignmentFile(str(W / tissue / "orig_clean_bam" / f"{lib}.bam"), "rb")
    p0_map = {pos - 1: (pos, ref, alt, gt, reg) for pos, ref, alt, gt, reg in body_snps_meta}
    frag_snp = {}
    for r in bam.fetch(until_eof=True):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
            continue
        if r.reference_name != "6" or r.mapping_quality < 1:
            continue
        s0, e0 = r.reference_start, r.reference_end
        if e0 is None:
            continue
        cands = {p0: p0_map[p0] for p0 in p0_map if s0 <= p0 < e0}
        if not cands:
            continue
        seq, quals = r.query_sequence, r.query_qualities
        if seq is None:
            continue
        qn = r.query_name
        for qp, rp in r.get_aligned_pairs(matches_only=False):
            if rp in cands and qp is not None:
                if quals is not None and quals[qp] < 13:
                    continue
                pos, ref, alt, _, _ = cands[rp]
                b = seq[qp].upper()
                if b == ref:
                    frag_snp.setdefault(pos, {})[qn] = 0
                elif b == alt:
                    frag_snp.setdefault(pos, {})[qn] = 1
    bam.close()
    out = {}
    for pos, ref, alt, gt, reg in body_snps_meta:
        d = frag_snp.get(pos, {})
        rc = sum(1 for v in d.values() if v == 0)
        ac = sum(1 for v in d.values() if v == 1)
        if rc + ac > 0:
            out[pos] = (rc, ac, gt)
    return tissue, lib, chip, out

def scan_modes_with_poly_mask(args):
    tissue, lib, chip, het_markers_poly, all_exonic_hets, anchor_gts, concordant_flag = args
    base_dir = W / tissue
    res = {}
    for mode in ["orig", "wasp2_ss", "wasp2_plain", "wasp2_intronic"]:
        bam_path = base_dir / ("orig_clean_bam" if mode == "orig" else mode) / f"{lib}.bam"
        if not bam_path.exists():
            res[mode] = None
            continue
        b = pysam.AlignmentFile(str(bam_path), "rb")
        frag_votes_poly = collections.defaultdict(lambda: [0, 0])
        frag_votes_ex = collections.defaultdict(lambda: [0, 0])
        frag_regions = collections.defaultdict(set)
        frag_introns = collections.defaultdict(set)
        snp_frag_allele = collections.defaultdict(dict)

        pos_meta = {p: (ref, alt, a0, a1, reg, True) for p, ref, alt, a0, a1, reg in het_markers_poly}
        for p, ref, alt, a0, a1, reg in all_exonic_hets:
            if p not in pos_meta:
                pos_meta[p] = (ref, alt, a0, a1, reg, False)
        p0_set = {p - 1: p for p in pos_meta}

        for r in b.fetch(until_eof=True):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
                continue
            if r.reference_name != "6" or r.mapping_quality < 1:
                continue
            qn = r.query_name
            rstart, rend = r.reference_start, r.reference_end
            if rend is None:
                continue
            if any(not (rend < s or rstart + 1 > e) for s, e in UPSTREAM_EXONS):
                frag_regions[qn].add("up_exon")
            if any(not (rend < s or rstart + 1 > e) for s, e in DOWNSTREAM_EXONS):
                frag_regions[qn].add("down_exon")
            if any(not (rend < s or rstart + 1 > e) for s, e in SKIPPED_EXONS):
                frag_regions[qn].add("skipped_exon")

            cur = rstart
            for op, ln in r.cigartuples or ():
                if op in (0, 2, 7, 8):
                    cur += ln
                elif op == 3:
                    frag_introns[qn].add((cur, cur + ln))
                    cur += ln

            if p0_set:
                cands = [p0 for p0 in p0_set if rstart <= p0 < rend]
                if cands:
                    seq, quals = r.query_sequence, r.query_qualities
                    if seq is None:
                        continue
                    cset = set(cands)
                    for qp, rp in r.get_aligned_pairs(matches_only=False):
                        if rp in cset and qp is not None:
                            if quals is not None and quals[qp] < 13:
                                continue
                            pos1 = rp + 1
                            ref, alt, a0, a1, reg, is_poly = pos_meta[pos1]
                            base = seq[qp].upper()
                            if base == ref:
                                aidx = 0
                            elif base == alt:
                                aidx = 1
                            else:
                                continue
                            hap = 0 if aidx == a0 else 1
                            if is_poly:
                                frag_votes_poly[qn][hap] += 1
                                frag_regions[qn].add(f"reg_{reg}")
                            if reg in ("Constit_Up", "Constit_Down"):
                                frag_votes_ex[qn][hap] += 1
                                frag_regions[qn].add(f"exreg_{reg}")
                            snp_frag_allele[pos1][qn] = (aidx, hap)
        b.close()

        counts = collections.Counter()
        for qn, (v0, v1) in frag_votes_poly.items():
            if v0 > 0 and v1 > 0:
                counts["discordant"] += 1
                continue
            hap = 0 if v0 > 0 else (1 if v1 > 0 else -1)
            if hap < 0:
                continue
            regs = frag_regions[qn]
            juncs = frag_introns[qn]
            has_up = "reg_Constit_Up" in regs
            has_dn = "reg_Constit_Down" in regs
            has_sk = "reg_Skipped3" in regs
            has_c8 = "reg_Intron_Constit8" in regs
            has_cas = "reg_Intron_Cassette" in regs
            touches_sk = "skipped_exon" in regs

            if (has_up or has_dn) and not has_sk and not has_c8 and not has_cas:
                counts[f"constit_exonic_h{hap}"] += 1
                if not touches_sk:
                    counts[f"constit_strict_noE8E10_h{hap}"] += 1
            if has_up and not has_dn and not has_sk and not has_c8 and not has_cas:
                counts[f"constit_up_only_h{hap}"] += 1
            if has_dn and not has_up and not has_sk and not has_c8 and not has_cas:
                counts[f"constit_down_only_h{hap}"] += 1
            if has_c8 and not has_up and not has_dn and not has_sk:
                counts[f"intron_constit8_poly_h{hap}"] += 1
            if (has_c8 or has_cas) and not has_up and not has_dn and not has_sk:
                counts[f"intron_all12_poly_h{hap}"] += 1

            if SKIP_E7_E11 in juncs:
                counts[f"junc_skip_E7_E11_h{hap}"] += 1
            if (37151070, 37156735) in juncs:
                counts[f"junc_inc_E7_E8_h{hap}"] += 1
            if juncs & CASSETTE_INC_JUNC:
                counts[f"junc_cassette_inc_any_h{hap}"] += 1
            if juncs & CONSTIT_JUNC:
                counts[f"junc_constit_canon_h{hap}"] += 1

        single_snp = {}
        for pos1 in EXON_MARKER_POS:
            if pos1 in snp_frag_allele:
                h0 = sum(1 for qn, (ai, hp) in snp_frag_allele[pos1].items() if hp == 0 and not (frag_votes_poly[qn][0] > 0 and frag_votes_poly[qn][1] > 0))
                h1 = sum(1 for qn, (ai, hp) in snp_frag_allele[pos1].items() if hp == 1 and not (frag_votes_poly[qn][0] > 0 and frag_votes_poly[qn][1] > 0))
                single_snp[pos1] = (h0, h1)
        res[mode] = (counts, single_snp)
    return tissue, lib, chip, anchor_gts, concordant_flag, res

def run_cmh_and_wilcoxon(tables_2x2, log2_vals):
    valid_t = [np.asarray(t, dtype=float) for t in tables_2x2 if np.sum(t) > 0]
    cmh_t = [t for t in valid_t if (t[0].sum() > 0 and t[1].sum() > 0 and t[:, 0].sum() > 0 and t[:, 1].sum() > 0)]
    if len(cmh_t) >= 2:
        try:
            st = StratifiedTable(cmh_t)
            or_cmh = float(st.oddsratio_pooled)
            ci_lo, ci_hi = [float(x) for x in st.oddsratio_pooled_confint()]
            p_cmh = float(st.test_null_odds().pvalue)
        except Exception:
            or_cmh, ci_lo, ci_hi, p_cmh = np.nan, np.nan, np.nan, np.nan
    elif len(cmh_t) == 1:
        or_f, p_cmh = stats.fisher_exact(cmh_t[0])
        or_cmh, ci_lo, ci_hi, p_cmh = float(or_f), np.nan, np.nan, float(p_cmh)
    else:
        or_cmh, ci_lo, ci_hi, p_cmh = np.nan, np.nan, np.nan, np.nan

    if len(log2_vals) >= 3:
        arr = np.asarray(log2_vals, dtype=float)
        p_wil = float(stats.wilcoxon(arr).pvalue) if np.any(arr != 0) else 1.0
        mean_l2, med_l2 = float(np.mean(arr)), float(np.median(arr))
        t_p = float(stats.ttest_1samp(arr, 0.0).pvalue)
    else:
        p_wil, mean_l2, med_l2, t_p = np.nan, np.nan, np.nan, np.nan
    return or_cmh, ci_lo, ci_hi, p_cmh, mean_l2, med_l2, p_wil, t_p, len(cmh_t)

def run_ase_stats(alt_counts, ref_counts):
    valid = [(a, r) for a, r in zip(alt_counts, ref_counts) if (a + r) >= 5]
    tot_a = sum(a for a, r in valid)
    tot_r = sum(r for a, r in valid)
    tot_n = tot_a + tot_r
    if not valid or tot_n == 0:
        return dict(n_samples=len(valid), tot_alt=0, tot_ref=0, pooled_frac=np.nan, pooled_binom_p=np.nan,
                    pooled_or=np.nan, mh_or=np.nan, mh_p=np.nan, geomean_or=np.nan, geomean_ci_lo=np.nan, geomean_ci_hi=np.nan,
                    mean_frac=np.nan, median_frac=np.nan, mean_log2=np.nan, median_log2=np.nan, wilcoxon_p=np.nan, ttest_p=np.nan)
    fracs = np.array([a / (a + r) for a, r in valid])
    l2s = np.array([math.log2((a + 0.5) / (r + 0.5)) for a, r in valid])
    p_binom = float(stats.binomtest(tot_a, tot_n, 0.5).pvalue)
    pooled_or = (tot_a / tot_r) if tot_r > 0 else np.inf
    num_l = sum((a - r) / 2.0 for a, r in valid)
    var_l = sum((a + r) / 4.0 for a, r in valid)
    z_mh = num_l / math.sqrt(var_l) if var_l > 0 else 0.0
    p_mh = float(2 * stats.norm.sf(abs(z_mh)))
    w_p = float(stats.wilcoxon(l2s).pvalue) if len(l2s) >= 3 and np.any(l2s != 0) else np.nan
    t_p = float(stats.ttest_1samp(l2s, 0.0).pvalue) if len(l2s) >= 3 else np.nan
    se_l2 = float(np.std(l2s, ddof=1) / math.sqrt(len(l2s))) if len(l2s) > 1 else np.nan
    gm_or = 2.0 ** float(np.mean(l2s))
    ci_lo = 2.0 ** (float(np.mean(l2s)) - 1.96 * se_l2) if not np.isnan(se_l2) else np.nan
    ci_hi = 2.0 ** (float(np.mean(l2s)) + 1.96 * se_l2) if not np.isnan(se_l2) else np.nan
    return dict(
        n_samples=len(valid), tot_alt=int(tot_a), tot_ref=int(tot_r),
        pooled_frac=tot_a / tot_n, pooled_binom_p=p_binom, pooled_or=pooled_or,
        mh_or=pooled_or, mh_p=p_mh, geomean_or=gm_or, geomean_ci_lo=ci_lo, geomean_ci_hi=ci_hi,
        mean_frac=float(np.mean(fracs)), median_frac=float(np.median(fracs)),
        mean_log2=float(np.mean(l2s)), median_log2=float(np.median(l2s)),
        wilcoxon_p=w_p, ttest_p=t_p,
    )

def main():
    t_data = {}
    snp_combined = collections.defaultdict(lambda: {0: [0, 0], 1: [0, 0], 2: [0, 0]})
    audit_rows = []
    for tissue in ["muscle", "liver"]:
        chips, chip_to_lib, snps = load_tissue_vcf(tissue)
        rna_idx = [i for i, ch in enumerate(chips) if ch in chip_to_lib]
        body_snps = sorted(p for p in snps if 37140752 <= p <= 37166191)
        reg_map = {p: classify_pos(p) for p in body_snps}
        qc_tasks = []
        for si in rna_idx:
            ch = chips[si]
            meta = [(p, snps[p][0], snps[p][1], snps[p][2][si], reg_map[p][1]) for p in body_snps]
            qc_tasks.append((tissue, chip_to_lib[ch], ch, si, meta))
        with concurrent.futures.ProcessPoolExecutor(max_workers=24) as pool:
            qc_res = list(pool.map(scan_orig_for_snp_qc, qc_tasks))

        for _, lib, chip, out in qc_res:
            for pos, (rc, ac, gt) in out.items():
                dos = 0 if gt == "0|0" else (2 if gt == "1|1" else 1)
                snp_combined[(tissue, pos)][dos][0] += rc
                snp_combined[(tissue, pos)][dos][1] += ac
                snp_combined[("BOTH", pos)][dos][0] += rc
                snp_combined[("BOTH", pos)][dos][1] += ac

        t_data[tissue] = (chips, chip_to_lib, snps, rna_idx, body_snps, reg_map, qc_res)

    poly_qc_rows = []
    poly_pass_pos = set()
    for pos in sorted({p for k, p in snp_combined if k == "BOTH"}):
        d0, d1, d2 = snp_combined[("BOTH", pos)][0], snp_combined[("BOTH", pos)][1], snp_combined[("BOTH", pos)][2]
        t0, t1, t2 = d0[0] + d0[1], d1[0] + d1[1], d2[0] + d2[1]
        f1 = d1[1] / t1 if t1 > 0 else np.nan
        f2 = d2[1] / t2 if t2 > 0 else np.nan
        rname, rgrp = classify_pos(pos)
        is_exon = rgrp in ("Constit_Up", "Constit_Down", "Skipped3")
        if is_exon:
            keep = True
            reason = "exonic_marker"
        elif t2 >= 3:
            keep = f2 >= 0.50
            reason = "1|1_alt_ge_50pct" if keep else "FAIL_1|1_monomorphic_ref"
        elif t1 >= 10:
            keep = (0.25 <= f1 <= 0.75) and (d1[1] >= 5)
            reason = "0|1_balanced" if keep else "FAIL_0|1_skew_or_no_alt"
        else:
            keep = False
            reason = "FAIL_insufficient_intronic_cov"
        if keep:
            poly_pass_pos.add(pos)
        poly_qc_rows.append({
            "pos": pos, "region": rname, "region_group": rgrp,
            "hom00_ref": d0[0], "hom00_alt": d0[1],
            "het_ref": d1[0], "het_alt": d1[1], "het_alt_frac": f1,
            "hom11_ref": d2[0], "hom11_alt": d2[1], "hom11_alt_frac": f2,
            "poly_pass": keep, "qc_reason": reason,
        })
    poly_df = pd.DataFrame(poly_qc_rows)
    poly_df.to_csv(OUT / "ws2_snp_polymorphism_qc.tsv", sep="\t", index=False)
    print(f"SNP Polymorphism QC: total={len(poly_df)}, pass={len(poly_pass_pos)}, intronic_pass={sum(1 for r in poly_qc_rows if r['poly_pass'] and 'intron' in r['region'])} / {sum(1 for r in poly_qc_rows if 'intron' in r['region'])}")

    lib_concordance = {}
    for tissue, (chips, chip_to_lib, snps, rna_idx, body_snps, reg_map, qc_res) in t_data.items():
        qc_by_lib = {lib: out for _, lib, _, out in qc_res}
        for si in rna_idx:
            ch = chips[si]
            lib = chip_to_lib[ch]
            out = qc_by_lib[lib]
            gt6897 = snps[37166897][2][si]
            gt9778 = snps[37159778][2][si]
            gt3090 = snps[37183090][2][si]
            gt_e13 = snps[37165831][2][si]
            vcfhet_ref = vcfhet_alt = 0
            any_ref = any_alt = 0
            for p in EXON_MARKER_POS:
                if p not in snps or p not in out:
                    continue
                rc, ac, pgt = out[p]
                any_ref += rc; any_alt += ac
                if pgt in ("0|1", "1|0"):
                    vcfhet_ref += rc; vcfhet_alt += ac
            vh_tot = vcfhet_ref + vcfhet_alt
            vh_af = vcfhet_alt / vh_tot if vh_tot > 0 else np.nan
            at_tot = any_ref + any_alt
            at_af = any_alt / at_tot if at_tot > 0 else np.nan

            if gt6897 in ("0|1", "1|0"):
                if vh_tot >= 20 and 0.10 <= vh_af <= 0.90 and vcfhet_alt >= 2 and vcfhet_ref >= 2:
                    cflag = "RNA_concordant_het"
                elif vh_tot >= 20 and (vh_af < 0.05 or vh_af > 0.95):
                    cflag = "RNA_discordant_mono"
                else:
                    cflag = "Low_cov_or_partial"
            elif gt6897 == "0|0" and gt_e13 == "0|0" and at_tot >= 50 and 0.15 <= at_af <= 0.85:
                cflag = "VCF_hom00_RNA_het_swap"
            elif gt6897 in ("0|0", "1|1"):
                if vh_tot >= 20 and 0.10 <= vh_af <= 0.90:
                    cflag = "Anchor_hom_RNA_concordant_exon_het"
                elif vh_tot >= 20:
                    cflag = "Anchor_hom_RNA_discordant_exon_mono"
                else:
                    cflag = "Anchor_hom_no_exon_het"
            else:
                cflag = "Other"

            rec = {
                "tissue": tissue, "lib": lib, "chip": ch,
                "gt_37166897": gt6897, "gt_37159778": gt9778, "gt_37183090": gt3090, "gt_37165831": gt_e13,
                "vcfhet_exon_ref": vcfhet_ref, "vcfhet_exon_alt": vcfhet_alt, "vcfhet_exon_alt_frac": vh_af,
                "all_7exons_ref": any_ref, "all_7exons_alt": any_alt, "all_7exons_alt_frac": at_af,
                "concordance_status": cflag,
            }
            audit_rows.append(rec)
            lib_concordance[(tissue, lib)] = rec

    aud_df = pd.DataFrame(audit_rows)
    aud_df.to_csv(OUT / "ws2_dna_rna_concordance_audit.tsv", sep="\t", index=False)
    print("\n=== DNA-RNA Concordance Summary ===")
    print(aud_df.groupby(["tissue", "concordance_status"]).size().to_string())

    test_rows = []
    single_snp_rows = []
    power_summary = {}

    for tissue, (chips, chip_to_lib, snps, rna_idx, body_snps, reg_map, _) in t_data.items():
        tasks = []
        for si in rna_idx:
            ch = chips[si]
            lib = chip_to_lib[ch]
            het_poly, het_ex = [], []
            for p in body_snps:
                gt = snps[p][2][si]
                if gt in ("0|1", "1|0"):
                    tup = (p, snps[p][0], snps[p][1], int(gt[0]), int(gt[2]), reg_map[p][1])
                    if p in poly_pass_pos:
                        het_poly.append(tup)
                    if reg_map[p][1] in ("Constit_Up", "Constit_Down"):
                        het_ex.append(tup)
            agts = {a: snps[a][2][si] for a in ANCHORS if a in snps}
            cflag = lib_concordance[(tissue, lib)]["concordance_status"]
            tasks.append((tissue, lib, ch, het_poly, het_ex, agts, cflag))

        with concurrent.futures.ProcessPoolExecutor(max_workers=24) as pool:
            res_all = list(pool.map(scan_modes_with_poly_mask, tasks))

        for anchor_pos in ANCHORS:
            by_grp = collections.defaultdict(list)
            for _, lib, ch, agts, cflag, res in res_all:
                agt = agts[anchor_pos]
                if agt in ("0|1", "1|0"):
                    alt_hap = 1 if agt[2] == "1" else 0
                    ref_hap = 1 - alt_hap
                    by_grp[("All_VCF_Het", alt_hap, ref_hap)]
                    by_grp["All_VCF_Het"].append((lib, alt_hap, ref_hap, res))
                    if cflag == "RNA_concordant_het":
                        by_grp["RNA_Concordant_Het"].append((lib, alt_hap, ref_hap, res))
                elif cflag == "Anchor_hom_RNA_concordant_exon_het":
                    by_grp[f"Hom_{agt}_ConcordantExonHet"].append((lib, 0, 1, res))

            for coh_name in ["RNA_Concordant_Het", "All_VCF_Het", "Hom_0|0_ConcordantExonHet", "Hom_1|1_ConcordantExonHet"]:
                grp = by_grp[coh_name]
                if not grp:
                    continue
                is_hom = coh_name.startswith("Hom_")
                modes_to_run = ["wasp2_ss", "wasp2_plain", "orig"] if not is_hom else ["wasp2_ss"]

                if not is_hom:
                    for m in modes_to_run:
                        for comp_nm, inc_k in [
                            ("skip_E7_E11_vs_inc_E7_E8", "junc_inc_E7_E8"),
                            ("skip_E7_E11_vs_cassette_inc_any", "junc_cassette_inc_any"),
                            ("skip_E7_E11_vs_constit_junc", "junc_constit_canon"),
                        ]:
                            tabs, l2s = [], []
                            tska = tskr = tinca = tincr = n_sk = 0
                            for lib, ah, rh, res in grp:
                                c = res[m][0]
                                ska, skr = c[f"junc_skip_E7_E11_h{ah}"], c[f"junc_skip_E7_E11_h{rh}"]
                                ina, inr = c[f"{inc_k}_h{ah}"], c[f"{inc_k}_h{rh}"]
                                tska += ska; tskr += skr; tinca += ina; tincr += inr
                                if ska + skr > 0: n_sk += 1
                                if (ska + skr + ina + inr) > 0: tabs.append([[ska, skr], [ina, inr]])
                                if (ska + skr) >= 1 and (ina + inr) >= 1:
                                    l2s.append(math.log2(((ska + 0.5) / (ina + 0.5)) / ((skr + 0.5) / (inr + 0.5))))
                            or_c, clo, chi, p_c, ml2, mdl2, pw, pt, ninf = run_cmh_and_wilcoxon(tabs, l2s)
                            or_p, p_p = stats.fisher_exact([[tska, tskr], [tinca, tincr]]) if (tska + tskr + tinca + tincr) > 0 else (np.nan, np.nan)
                            n_sk_tot = tska + tskr
                            md_or_low = math.exp(-2.8016 * 2.0 / math.sqrt(n_sk_tot)) if n_sk_tot >= 4 else np.nan
                            if n_sk_tot >= 4 and or_c > 0 and not np.isnan(or_c):
                                pwr = float(stats.norm.cdf(abs(math.log(or_c)) * math.sqrt(n_sk_tot) / 2.0 - 1.96))
                            else:
                                pwr = np.nan
                            test_rows.append({
                                "tissue": tissue, "cohort": coh_name, "anchor_pos": anchor_pos, "test": "2A_AS_Splicing",
                                "mode": m, "comparison": comp_nm, "n_libs": len(grp), "n_informative": ninf, "n_with_skip": n_sk,
                                "alt_count": tska, "ref_count": tskr, "other_alt": tinca, "other_ref": tincr,
                                "pooled_or_or_frac": float(or_p), "pooled_p": float(p_p),
                                "cmh_or": or_c, "ci_lo": clo, "ci_hi": chi, "cmh_p": p_c,
                                "mean_log2": ml2, "median_log2": mdl2, "wilcoxon_p": pw, "ttest_p": pt,
                                "md_or_80pct_pwr": md_or_low, "posthoc_pwr": pwr,
                            })
                            if anchor_pos == 37166897 and coh_name == "RNA_Concordant_Het" and m == "wasp2_ss" and comp_nm == "skip_E7_E11_vs_cassette_inc_any":
                                power_summary[tissue] = {"n_skip_phased": int(n_sk_tot), "n_animals_with_skip": int(n_sk), "cmh_or": or_c, "cmh_p": p_c, "md_or_80pct": md_or_low, "posthoc_pwr": pwr}

                for m in modes_to_run:
                    for comp_nm, kpref in [
                        ("constit10_exon_ASE", "constit_exonic"),
                        ("constit10_strict_noE8E10_ASE", "constit_strict_noE8E10"),
                        ("constit_upstream_E5_E7_ASE", "constit_up_only"),
                        ("constit_downstream_E12_E13_ASE", "constit_down_only"),
                        ("constit_splice_junction_ASE", "junc_constit_canon"),
                    ]:
                        ac_l = [res[m][0][f"{kpref}_h{ah}"] for _, ah, _, res in grp]
                        rc_l = [res[m][0][f"{kpref}_h{rh}"] for _, _, rh, res in grp]
                        st = run_ase_stats(ac_l, rc_l)
                        test_rows.append({
                            "tissue": tissue, "cohort": coh_name, "anchor_pos": anchor_pos, "test": "2B_Constit_Exon_ASE",
                            "mode": m, "comparison": comp_nm, "n_libs": len(grp), "n_informative": st["n_samples"], "n_with_skip": 0,
                            "alt_count": st["tot_alt"], "ref_count": st["tot_ref"], "other_alt": 0, "other_ref": 0,
                            "pooled_or_or_frac": st["pooled_frac"], "pooled_p": st["pooled_binom_p"],
                            "cmh_or": st["geomean_or"], "ci_lo": st["geomean_ci_lo"], "ci_hi": st["geomean_ci_hi"], "cmh_p": st["mh_p"],
                            "mean_log2": st["mean_log2"], "median_log2": st["median_log2"], "wilcoxon_p": st["wilcoxon_p"], "ttest_p": st["ttest_p"],
                            "md_or_80pct_pwr": np.nan, "posthoc_pwr": np.nan,
                        })

                for m in (["wasp2_intronic", "orig"] if not is_hom else ["wasp2_intronic"]):
                    for comp_nm, kpref in [
                        ("intron_constit8_poly_unspliced_ASE", "intron_constit8_poly"),
                        ("intron_all12_poly_unspliced_ASE", "intron_all12_poly"),
                    ]:
                        ac_l = [res[m][0][f"{kpref}_h{ah}"] for _, ah, _, res in grp]
                        rc_l = [res[m][0][f"{kpref}_h{rh}"] for _, _, rh, res in grp]
                        st = run_ase_stats(ac_l, rc_l)
                        test_rows.append({
                            "tissue": tissue, "cohort": coh_name, "anchor_pos": anchor_pos, "test": "2C_Intronic_Poly_ASE",
                            "mode": m, "comparison": comp_nm, "n_libs": len(grp), "n_informative": st["n_samples"], "n_with_skip": 0,
                            "alt_count": st["tot_alt"], "ref_count": st["tot_ref"], "other_alt": 0, "other_ref": 0,
                            "pooled_or_or_frac": st["pooled_frac"], "pooled_p": st["pooled_binom_p"],
                            "cmh_or": st["geomean_or"], "ci_lo": st["geomean_ci_lo"], "ci_hi": st["geomean_ci_hi"], "cmh_p": st["mh_p"],
                            "mean_log2": st["mean_log2"], "median_log2": st["median_log2"], "wilcoxon_p": st["wilcoxon_p"], "ttest_p": st["ttest_p"],
                            "md_or_80pct_pwr": np.nan, "posthoc_pwr": np.nan,
                        })

                if not is_hom:
                    for icomp, ik in [
                        ("paired_ConstitExon_vs_IntronConstit8_poly", "intron_constit8_poly"),
                        ("paired_ConstitExon_vs_IntronAll12_poly", "intron_all12_poly"),
                    ]:
                        tabs, deltas = [], []
                        ea_s = er_s = ia_s = ir_s = 0
                        for _, ah, rh, res in grp:
                            ea, er = res["wasp2_ss"][0][f"constit_strict_noE8E10_h{ah}"], res["wasp2_ss"][0][f"constit_strict_noE8E10_h{rh}"]
                            ia, ir = res["wasp2_intronic"][0][f"{ik}_h{ah}"], res["wasp2_intronic"][0][f"{ik}_h{rh}"]
                            if (ea + er) >= 5 and (ia + ir) >= 5:
                                ea_s += ea; er_s += er; ia_s += ia; ir_s += ir
                                tabs.append([[ea, er], [ia, ir]])
                                deltas.append(math.log2((ea + 0.5) / (er + 0.5)) - math.log2((ia + 0.5) / (ir + 0.5)))
                        or_c, clo, chi, p_c, ml2, mdl2, pw, pt, ninf = run_cmh_and_wilcoxon(tabs, deltas)
                        or_p, p_p = stats.fisher_exact([[ea_s, er_s], [ia_s, ir_s]]) if (ea_s + er_s > 0 and ia_s + ir_s > 0) else (np.nan, np.nan)
                        test_rows.append({
                            "tissue": tissue, "cohort": coh_name, "anchor_pos": anchor_pos, "test": "2C_Paired_Exon_vs_Intron_Poly",
                            "mode": "wasp2_ss_vs_intronic", "comparison": icomp, "n_libs": len(grp), "n_informative": ninf, "n_with_skip": 0,
                            "alt_count": ea_s, "ref_count": er_s, "other_alt": ia_s, "other_ref": ir_s,
                            "pooled_or_or_frac": float(or_p), "pooled_p": float(p_p),
                            "cmh_or": or_c, "ci_lo": clo, "ci_hi": chi, "cmh_p": p_c,
                            "mean_log2": ml2, "median_log2": mdl2, "wilcoxon_p": pw, "ttest_p": pt,
                            "md_or_80pct_pwr": np.nan, "posthoc_pwr": np.nan,
                        })

            if anchor_pos == 37166897:
                grp_conc = by_grp["RNA_Concordant_Het"]
                for m in ["orig", "wasp2_ss", "wasp2_plain"]:
                    for pos1 in EXON_MARKER_POS:
                        ac_l = [res[m][1].get(pos1, (0, 0))[ah] for _, ah, _, res in grp_conc if pos1 in res[m][1]]
                        rc_l = [res[m][1].get(pos1, (0, 0))[rh] for _, _, rh, res in grp_conc if pos1 in res[m][1]]
                        st = run_ase_stats(ac_l, rc_l)
                        rnm, _ = classify_pos(pos1)
                        single_snp_rows.append({
                            "tissue": tissue, "cohort": "RNA_Concordant_Het_37166897", "mode": m,
                            "snp_pos": pos1, "exon": rnm, **st,
                        })

    pd.DataFrame(test_rows).to_csv(OUT / "ws2_concordant_allelic_tests.tsv", sep="\t", index=False)
    pd.DataFrame(single_snp_rows).to_csv(OUT / "ws2_single_exonic_snp_ase.tsv", sep="\t", index=False)
    (OUT / "ws2_summary.json").write_text(json.dumps({"power_2A_37166897": power_summary}, indent=2), encoding="utf-8")

    df_t = pd.DataFrame(test_rows)
    print("\n=== [WS2 CONCORDANT COHORT (37166897 anchor, wasp2_ss / wasp2_intronic)] ===")
    sub = df_t[(df_t["anchor_pos"] == 37166897) & (df_t["cohort"] == "RNA_Concordant_Het") & (df_t["mode"].isin(["wasp2_ss", "wasp2_intronic", "wasp2_ss_vs_intronic"]))]
    print(sub[["tissue", "test", "comparison", "n_informative", "alt_count", "ref_count", "pooled_or_or_frac", "cmh_or", "ci_lo", "ci_hi", "cmh_p", "median_log2", "wilcoxon_p"]].to_string(index=False))

    print("\n=== [WS2 SINGLE EXONIC SNP ASE (RNA_Concordant_Het_37166897, orig vs wasp2_ss)] ===")
    df_s = pd.DataFrame(single_snp_rows)
    print(df_s[df_s["mode"].isin(["orig", "wasp2_ss"])][["tissue", "mode", "snp_pos", "exon", "n_samples", "tot_alt", "tot_ref", "pooled_frac", "mean_frac", "median_log2", "wilcoxon_p"]].to_string(index=False))
    print("WS2_CONCORDANT_REFINEMENT_DONE")

if __name__ == "__main__":
    main()
