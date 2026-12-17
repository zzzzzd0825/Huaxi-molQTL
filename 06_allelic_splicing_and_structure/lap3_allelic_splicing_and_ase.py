"""Quantify WASP2 phased haplotype splicing and allele-specific expression at LAP3."""
import os as _molqtl_os
def _molqtl_env(name: str) -> str:
    val = _molqtl_os.environ.get(name, "").strip()
    if not val:
        raise RuntimeError(f"Missing required environment variable: {name}")
    return val

import collections, concurrent.futures, json, math, os, subprocess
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
UPSTREAM_EXONS = [(s, e) for nm, s, e in EXONS[:7]]
DOWNSTREAM_EXONS = [(s, e) for nm, s, e in EXONS[10:]]
SKIPPED_EXONS = [(s, e) for nm, s, e in EXONS[7:10]]
ANCHORS = [37166897, 37159778, 37183090, 37151618, 37142174]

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

def load_tissue_meta(tissue: str):
    d = W / tissue
    vcf = d / "lap3_cis.phased.vcf.gz"
    chips = subprocess.check_output([BT, "query", "-l", str(vcf)], text=True).splitlines()
    raw = subprocess.check_output(
        [BT, "query", "-r", "6:37140700-37185000", "-f", "%POS\t%REF\t%ALT[\t%GT]\n", str(vcf)],
        text=True,
    ).splitlines()
    chip_to_lib = {}
    for line in (d / "dna2rna.txt").read_text().splitlines():
        if not line.strip():
            continue
        p = line.split()
        lib = p[1].rsplit("/", 1)[1].replace(".sort.bam", "")
        chip_to_lib[p[0]] = lib

    snps = {}
    for line in raw:
        c = line.split("\t")
        pos = int(c[0])
        ref, alt = c[1], c[2]
        if len(ref) != 1 or len(alt) != 1 or "," in alt:
            continue
        gts = c[3:]
        snps[pos] = (ref, alt, gts)
    return chips, chip_to_lib, snps

def process_library(args):
    tissue, lib, chip, het_markers, anchor_gts = args
    base_dir = W / tissue
    modes = ["orig", "wasp2_ss", "wasp2_plain", "wasp2_intronic"]
    res = {}
    for mode in modes:
        bam_path = base_dir / ("orig_clean_bam" if mode == "orig" else mode) / f"{lib}.bam"
        if not bam_path.exists():
            res[mode] = None
            continue
        b = pysam.AlignmentFile(str(bam_path), "rb")
        frag_votes = collections.defaultdict(lambda: [0, 0])
        frag_snp_hits = {}
        frag_regions = collections.defaultdict(set)
        frag_introns = collections.defaultdict(set)
        snp_allele_counts = {pos: [0, 0, 0, 0] for pos, *_ in het_markers}
        het_dict = {pos: (ref, alt, a0, a1, reg) for pos, ref, alt, a0, a1, reg in het_markers}
        het_positions_0 = {pos - 1: pos for pos, *_ in het_markers}

        for read in b.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate or read.is_qcfail:
                continue
            if read.reference_name != "6" or read.mapping_quality < 1:
                continue
            qn = read.query_name
            rstart, rend = read.reference_start, read.reference_end
            if rend is None:
                continue
            if any(not (rend < s or rstart + 1 > e) for s, e in UPSTREAM_EXONS):
                frag_regions[qn].add("up_exon")
            if any(not (rend < s or rstart + 1 > e) for s, e in DOWNSTREAM_EXONS):
                frag_regions[qn].add("down_exon")
            if any(not (rend < s or rstart + 1 > e) for s, e in SKIPPED_EXONS):
                frag_regions[qn].add("skipped_exon")

            cur = rstart
            has_n = False
            for op, ln in read.cigartuples or ():
                if op in (0, 2, 7, 8):
                    cur += ln
                elif op == 3:
                    has_n = True
                    frag_introns[qn].add((cur, cur + ln))
                    cur += ln
            frag_regions[qn].add("spliced" if has_n else "unspliced_read")

            if het_dict:
                cand_0 = [p0 for p0 in het_positions_0 if rstart <= p0 < rend]
                if cand_0:
                    seq = read.query_sequence
                    quals = read.query_qualities
                    if seq is None:
                        continue
                    pairs = read.get_aligned_pairs(matches_only=False)
                    cand_set = set(cand_0)
                    for qpos, rpos in pairs:
                        if rpos in cand_set and qpos is not None:
                            if quals is not None and quals[qpos] < 13:
                                continue
                            base = seq[qpos].upper()
                            pos1 = rpos + 1
                            ref, alt, a0, a1, reg = het_dict[pos1]
                            if base == ref:
                                aidx = 0
                            elif base == alt:
                                aidx = 1
                            else:
                                continue
                            if aidx == a0:
                                frag_votes[qn][0] += 1
                            else:
                                frag_votes[qn][1] += 1
                            frag_regions[qn].add(f"reg_{reg}")
                            frag_snp_hits.setdefault(qn, {})[pos1] = aidx
        b.close()

        discordant_frags = 0
        snp_seen_frags = {pos: set() for pos, *_ in het_markers}
        for qn, pos_map in frag_snp_hits.items():
            v0, v1 = frag_votes[qn]
            if v0 > 0 and v1 > 0:
                discordant_frags += 1
                continue
            for pos1, aidx in pos_map.items():
                if qn not in snp_seen_frags[pos1]:
                    snp_seen_frags[pos1].add(qn)
                    snp_allele_counts[pos1][aidx] += 1

        counts = collections.Counter()
        counts["discordant_frags"] = discordant_frags
        for qn, (v0, v1) in frag_votes.items():
            if v0 > 0 and v1 > 0:
                continue
            hap = 0 if v0 > 0 else (1 if v1 > 0 else -1)
            if hap < 0:
                continue
            regs = frag_regions[qn]
            juncs = frag_introns[qn]

            has_up_m = "reg_Constit_Up" in regs
            has_dn_m = "reg_Constit_Down" in regs
            has_sk_m = "reg_Skipped3" in regs
            has_in_c8 = "reg_Intron_Constit8" in regs
            has_in_cas = "reg_Intron_Cassette" in regs
            touches_sk_exon = "skipped_exon" in regs

            if (has_up_m or has_dn_m) and not has_sk_m and not has_in_c8 and not has_in_cas:
                counts[f"constit_exonic_h{hap}"] += 1
                if not touches_sk_exon:
                    counts[f"constit_strict_noE8E10_h{hap}"] += 1
            if has_up_m and not has_dn_m and not has_sk_m and not has_in_c8 and not has_in_cas:
                counts[f"constit_up_only_h{hap}"] += 1
            if has_dn_m and not has_up_m and not has_sk_m and not has_in_c8 and not has_in_cas:
                counts[f"constit_down_only_h{hap}"] += 1
            if has_in_c8 and not has_up_m and not has_dn_m and not has_sk_m:
                counts[f"intron_constit8_h{hap}"] += 1
            if (has_in_c8 or has_in_cas) and not has_up_m and not has_dn_m and not has_sk_m:
                counts[f"intron_all12_h{hap}"] += 1

            if SKIP_E7_E11 in juncs:
                counts[f"junc_skip_E7_E11_h{hap}"] += 1
            if (37151070, 37156735) in juncs:
                counts[f"junc_inc_E7_E8_h{hap}"] += 1
            if juncs & CASSETTE_INC_JUNC:
                counts[f"junc_cassette_inc_any_h{hap}"] += 1
            if juncs & CONSTIT_JUNC:
                counts[f"junc_constit_canon_h{hap}"] += 1

        res[mode] = (counts, snp_allele_counts)
    return tissue, lib, chip, anchor_gts, res

def phased_ld(gts_a, gts_b):
    h00 = h01 = h10 = h11 = 0
    dual_het = 0
    same_phase = opp_phase = 0
    for ga, gb in zip(gts_a, gts_b):
        if "|" not in ga or "|" not in gb:
            continue
        a0, a1 = int(ga[0]), int(ga[2])
        b0, b1 = int(gb[0]), int(gb[2])
        for x, y in ((a0, b0), (a1, b1)):
            if x == 0 and y == 0: h00 += 1
            elif x == 0 and y == 1: h01 += 1
            elif x == 1 and y == 0: h10 += 1
            else: h11 += 1
        if a0 != a1 and b0 != b1:
            dual_het += 1
            if a0 == b0:
                same_phase += 1
            else:
                opp_phase += 1
    n = h00 + h01 + h10 + h11
    if n == 0:
        return 0.0, 0.0, 0.0, dual_het, same_phase, opp_phase
    p1 = (h10 + h11) / n
    q1 = (h01 + h11) / n
    D = (h11 / n) - p1 * q1
    denom = math.sqrt(max(1e-18, p1 * (1 - p1) * q1 * (1 - q1)))
    r = D / denom
    if D > 0:
        dmax = min(p1 * (1 - q1), (1 - p1) * q1)
    else:
        dmax = min(p1 * q1, (1 - p1) * (1 - q1))
    dp = abs(D) / dmax if dmax > 0 else 0.0
    return r, r * r, dp, dual_het, same_phase, opp_phase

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
        or_cmh = float(or_f)
        ci_lo, ci_hi, p_cmh = np.nan, np.nan, float(p_cmh)
    else:
        or_cmh, ci_lo, ci_hi, p_cmh = np.nan, np.nan, np.nan, np.nan

    if len(log2_vals) >= 3:
        arr = np.asarray(log2_vals, dtype=float)
        nonzero = arr[arr != 0]
        if len(nonzero) >= 3:
            p_wil = float(stats.wilcoxon(arr).pvalue)
        else:
            p_wil = 1.0
        mean_l2 = float(np.mean(arr))
        med_l2 = float(np.median(arr))
        t_p = float(stats.ttest_1samp(arr, 0.0).pvalue)
    else:
        p_wil, mean_l2, med_l2, t_p = np.nan, np.nan, np.nan, np.nan
    return or_cmh, ci_lo, ci_hi, p_cmh, mean_l2, med_l2, p_wil, t_p, len(cmh_t)

def run_ase_binomial_and_wilcoxon(alt_counts, ref_counts):
    valid = [(a, r) for a, r in zip(alt_counts, ref_counts) if (a + r) >= 5]
    tot_a = sum(a for a, r in valid)
    tot_r = sum(r for a, r in valid)
    tot_n = tot_a + tot_r
    if not valid or tot_n == 0:
        return dict(n_samples=len(valid), tot_alt=0, tot_ref=0, pooled_frac=np.nan, pooled_binom_p=np.nan,
                    cmh_or=np.nan, cmh_ci_lo=np.nan, cmh_ci_hi=np.nan, cmh_p=np.nan,
                    mean_sample_frac=np.nan, median_log2=np.nan, mean_log2=np.nan, wilcoxon_p=np.nan, ttest_p=np.nan)
    fracs = np.array([a / (a + r) for a, r in valid])
    l2s = np.array([math.log2((a + 0.5) / (r + 0.5)) for a, r in valid])
    p_binom = float(stats.binomtest(tot_a, tot_n, 0.5).pvalue)
    w_p = float(stats.wilcoxon(l2s).pvalue) if len(l2s) >= 3 and np.any(l2s != 0) else np.nan
    t_p = float(stats.ttest_1samp(l2s, 0.0).pvalue) if len(l2s) >= 3 else np.nan
    num_l = sum((a - r) / 2.0 for a, r in valid)
    var_l = sum((a + r) / 4.0 for a, r in valid)
    z_mh = num_l / math.sqrt(var_l) if var_l > 0 else 0.0
    p_mh = float(2 * stats.norm.sf(abs(z_mh)))
    se_mean_l2 = float(np.std(l2s, ddof=1) / math.sqrt(len(l2s))) if len(l2s) > 1 else np.nan
    or_samp = 2.0 ** float(np.mean(l2s))
    ci_lo = 2.0 ** (float(np.mean(l2s)) - 1.96 * se_mean_l2) if not np.isnan(se_mean_l2) else np.nan
    ci_hi = 2.0 ** (float(np.mean(l2s)) + 1.96 * se_mean_l2) if not np.isnan(se_mean_l2) else np.nan
    return dict(
        n_samples=len(valid), tot_alt=int(tot_a), tot_ref=int(tot_r),
        pooled_frac=tot_a / tot_n, pooled_binom_p=p_binom,
        cmh_or=or_samp, cmh_ci_lo=ci_lo, cmh_ci_hi=ci_hi, cmh_p=p_mh,
        mean_sample_frac=float(np.mean(fracs)), median_log2=float(np.median(l2s)), mean_log2=float(np.mean(l2s)),
        wilcoxon_p=w_p, ttest_p=t_p,
    )

def main():
    marker_audit_rows = []
    per_sample_rows = []
    test_summary_rows = []

    for tissue in ["muscle", "liver"]:
        chips, chip_to_lib, snps = load_tissue_meta(tissue)
        rna_idx = [i for i, ch in enumerate(chips) if ch in chip_to_lib]
        print(f"=== [{tissue}] VCF samples={len(chips)}, RNA-matched libs={len(rna_idx)} ===")

        rna_snp_gts = {pos: (ref, alt, [gts[i] for i in rna_idx]) for pos, (ref, alt, gts) in snps.items()}
        anchor_gts_rna = {a: rna_snp_gts[a] for a in ANCHORS if a in rna_snp_gts}

        body_snps = sorted(p for p in rna_snp_gts if 37140752 <= p <= 37166191)
        snp_reg_info = {p: classify_pos(p) for p in body_snps}

        tasks = []
        for pos_in_list, chip_i in enumerate(rna_idx):
            chip = chips[chip_i]
            lib = chip_to_lib[chip]
            het_markers = []
            for p in body_snps:
                ref, alt, gts = rna_snp_gts[p]
                gt = gts[pos_in_list]
                if gt in ("0|1", "1|0"):
                    het_markers.append((p, ref, alt, int(gt[0]), int(gt[2]), snp_reg_info[p][1]))
            agts = {a: anchor_gts_rna[a][2][pos_in_list] for a in anchor_gts_rna}
            tasks.append((tissue, lib, chip, het_markers, agts))

        with concurrent.futures.ProcessPoolExecutor(max_workers=24) as pool:
            results = list(pool.map(process_library, tasks))

        mode_snp_counts = {m: collections.defaultdict(lambda: [0, 0, 0]) for m in ["orig", "wasp2_ss", "wasp2_plain", "wasp2_intronic"]}
        mode_snp_sample_fracs = {m: collections.defaultdict(list) for m in ["orig", "wasp2_ss", "wasp2_plain", "wasp2_intronic"]}
        for _, lib, chip, agts, res in results:
            for m, val in res.items():
                if val is None:
                    continue
                _, s_counts = val
                for p, (rc, ac, _, _) in s_counts.items():
                    if rc + ac > 0:
                        mode_snp_counts[m][p][0] += 1
                        mode_snp_counts[m][p][1] += rc
                        mode_snp_counts[m][p][2] += ac
                        if rc + ac >= 5:
                            mode_snp_sample_fracs[m][p].append(ac / (rc + ac))

        for p in body_snps:
            ref, alt, gts = rna_snp_gts[p]
            n_het = sum(1 for gt in gts if gt in ("0|1", "1|0"))
            af = sum(int(gt[0]) + int(gt[2]) for gt in gts if "|" in gt) / (2.0 * len(gts))
            r_6897, r2_6897, dp_6897, dh_6897, same_6897, opp_6897 = phased_ld(gts, anchor_gts_rna[37166897][2])
            r_9778, r2_9778, dp_9778, dh_9778, _, _ = phased_ld(gts, anchor_gts_rna[37159778][2])
            r_3090, r2_3090, dp_3090, dh_3090, _, _ = phased_ld(gts, anchor_gts_rna[37183090][2])
            rname, rgrp = snp_reg_info[p]
            row = {
                "tissue": tissue, "pos": p, "ref": ref, "alt": alt, "maf": min(af, 1 - af),
                "region": rname, "region_group": rgrp, "n_rna_het": n_het,
                "dual_het_37166897": dh_6897, "same_phase_37166897": same_6897, "opp_phase_37166897": opp_6897,
                "r_37166897": r_6897, "r2_37166897": r2_6897, "Dprime_37166897": dp_6897,
                "dual_het_37159778": dh_9778, "r2_37159778": r2_9778,
                "dual_het_37183090": dh_3090, "r2_37183090": r2_3090,
            }
            for m in ["orig", "wasp2_ss", "wasp2_plain", "wasp2_intronic"]:
                nlib, rtot, atot = mode_snp_counts[m][p]
                fracs = mode_snp_sample_fracs[m][p]
                row[f"{m}_het_libs"] = nlib
                row[f"{m}_tot_ref"] = rtot
                row[f"{m}_tot_alt"] = atot
                row[f"{m}_alt_frac"] = atot / (rtot + atot) if (rtot + atot) > 0 else np.nan
                row[f"{m}_mean_het_alt_frac_ge5"] = float(np.mean(fracs)) if fracs else np.nan
            marker_audit_rows.append(row)

        per_samp_by_mode = collections.defaultdict(list)
        for _, lib, chip, agts, res in results:
            for anchor_pos in [37166897, 37159778, 37183090]:
                if anchor_pos not in agts:
                    continue
                aref, aalt, _ = anchor_gts_rna[anchor_pos]
                agt = agts[anchor_pos]
                a0, a1 = int(agt[0]), int(agt[2])
                if agt in ("0|1", "1|0"):
                    alt_hap = 1 if a1 == 1 else 0
                    ref_hap = 1 - alt_hap
                    zyg = "het"
                else:
                    alt_hap, ref_hap = 0, 1
                    zyg = f"hom_{agt}"

                for m in ["orig", "wasp2_ss", "wasp2_plain", "wasp2_intronic"]:
                    if res[m] is None:
                        continue
                    c, _ = res[m]
                    def g(k_prefix):
                        return c.get(f"{k_prefix}_h{alt_hap}", 0), c.get(f"{k_prefix}_h{ref_hap}", 0)

                    sk_a, sk_r = g("junc_skip_E7_E11")
                    e78_a, e78_r = g("junc_inc_E7_E8")
                    cas_a, cas_r = g("junc_cassette_inc_any")
                    con_j_a, con_j_r = g("junc_constit_canon")
                    cex_a, cex_r = g("constit_exonic")
                    cex_strict_a, cex_strict_r = g("constit_strict_noE8E10")
                    cup_a, cup_r = g("constit_up_only")
                    cdn_a, cdn_r = g("constit_down_only")
                    ic8_a, ic8_r = g("intron_constit8")
                    ia12_a, ia12_r = g("intron_all12")

                    rec = {
                        "tissue": tissue, "lib": lib, "chip": chip, "anchor_pos": anchor_pos,
                        "anchor_ref": aref, "anchor_alt": aalt, "anchor_gt": agt, "anchor_zyg": zyg,
                        "mode": m, "discordant_frags": c.get("discordant_frags", 0),
                        "skip_E7_E11_alt": sk_a, "skip_E7_E11_ref": sk_r,
                        "inc_E7_E8_alt": e78_a, "inc_E7_E8_ref": e78_r,
                        "cassette_inc_any_alt": cas_a, "cassette_inc_any_ref": cas_r,
                        "constit_junc_alt": con_j_a, "constit_junc_ref": con_j_r,
                        "constit_exon_alt": cex_a, "constit_exon_ref": cex_r,
                        "constit_strict_noE8E10_alt": cex_strict_a, "constit_strict_noE8E10_ref": cex_strict_r,
                        "constit_up_E5_E7_alt": cup_a, "constit_up_E5_E7_ref": cup_r,
                        "constit_down_E12_E13_alt": cdn_a, "constit_down_E12_E13_ref": cdn_r,
                        "intron_constit8_alt": ic8_a, "intron_constit8_ref": ic8_r,
                        "intron_all12_alt": ia12_a, "intron_all12_ref": ia12_r,
                    }
                    per_samp_by_mode[(anchor_pos, m, zyg)].append(rec)
                    if anchor_pos == 37166897 or zyg == "het":
                        per_sample_rows.append(rec)

        for anchor_pos in [37166897, 37159778, 37183090]:
            for m in ["orig", "wasp2_ss", "wasp2_plain"]:
                hets = per_samp_by_mode[(anchor_pos, m, "het")]
                for comp_name, inc_a_col, inc_r_col in [
                    ("skip_E7_E11_vs_inc_E7_E8", "inc_E7_E8_alt", "inc_E7_E8_ref"),
                    ("skip_E7_E11_vs_cassette_inc_any", "cassette_inc_any_alt", "cassette_inc_any_ref"),
                    ("skip_E7_E11_vs_constit_junc", "constit_junc_alt", "constit_junc_ref"),
                ]:
                    tabs = []
                    l2s = []
                    tot_ska = tot_skr = tot_inca = tot_incr = 0
                    n_pos_skip = 0
                    for r in hets:
                        ska, skr = r["skip_E7_E11_alt"], r["skip_E7_E11_ref"]
                        inca, incr = r[inc_a_col], r[inc_r_col]
                        tot_ska += ska; tot_skr += skr; tot_inca += inca; tot_incr += incr
                        if ska + skr > 0:
                            n_pos_skip += 1
                        if (ska + skr + inca + incr) > 0:
                            tabs.append([[ska, skr], [inca, incr]])
                        if (ska + skr) >= 1 and (inca + incr) >= 1:
                            l2s.append(math.log2(((ska + 0.5) / (inca + 0.5)) / ((skr + 0.5) / (incr + 0.5))))
                    or_cmh, ci_lo, ci_hi, p_cmh, mean_l2, med_l2, p_wil, t_p, n_tab = run_cmh_and_wilcoxon(tabs, l2s)
                    if (tot_ska + tot_skr + tot_inca + tot_incr) > 0:
                        or_pool, p_pool = stats.fisher_exact([[tot_ska, tot_skr], [tot_inca, tot_incr]])
                    else:
                        or_pool, p_pool = np.nan, np.nan
                    test_summary_rows.append({
                        "tissue": tissue, "test": "2A_AS_Splicing", "anchor_pos": anchor_pos, "zyg_group": "het",
                        "mode": m, "comparison": comp_name, "n_libs": len(hets), "n_informative": n_tab,
                        "n_with_skip": n_pos_skip,
                        "alt_event": tot_ska, "ref_event": tot_skr, "alt_other": tot_inca, "ref_other": tot_incr,
                        "pooled_fisher_or": float(or_pool), "pooled_fisher_p": float(p_pool),
                        "cmh_or": or_cmh, "cmh_ci_lo": ci_lo, "cmh_ci_hi": ci_hi, "cmh_p": p_cmh,
                        "mean_log2": mean_l2, "median_log2": med_l2, "wilcoxon_p": p_wil, "ttest_p": t_p,
                    })

            for m in ["orig", "wasp2_ss", "wasp2_plain"]:
                for zyg_grp in ["het", "hom_0|0", "hom_1|1"]:
                    grp = per_samp_by_mode[(anchor_pos, m, zyg_grp)]
                    if zyg_grp != "het" and m != "wasp2_ss":
                        continue
                    for comp_name, c_alt, c_ref in [
                        ("constit10_exon_ASE", "constit_exon_alt", "constit_exon_ref"),
                        ("constit10_strict_noE8E10_ASE", "constit_strict_noE8E10_alt", "constit_strict_noE8E10_ref"),
                        ("constit_upstream_E5_E7_ASE", "constit_up_E5_E7_alt", "constit_up_E5_E7_ref"),
                        ("constit_downstream_E12_E13_ASE", "constit_down_E12_E13_alt", "constit_down_E12_E13_ref"),
                        ("constit_splice_junction_ASE", "constit_junc_alt", "constit_junc_ref"),
                    ]:
                        st = run_ase_binomial_and_wilcoxon([r[c_alt] for r in grp], [r[c_ref] for r in grp])
                        test_summary_rows.append({
                            "tissue": tissue, "test": "2B_Constit_Exon_ASE", "anchor_pos": anchor_pos, "zyg_group": zyg_grp,
                            "mode": m, "comparison": comp_name, "n_libs": len(grp), "n_informative": st["n_samples"],
                            "n_with_skip": 0,
                            "alt_event": st["tot_alt"], "ref_event": st["tot_ref"], "alt_other": 0, "ref_other": 0,
                            "pooled_fisher_or": st["pooled_frac"], "pooled_fisher_p": st["pooled_binom_p"],
                            "cmh_or": st["cmh_or"], "cmh_ci_lo": st["cmh_ci_lo"], "cmh_ci_hi": st["cmh_ci_hi"], "cmh_p": st["cmh_p"],
                            "mean_log2": st["mean_log2"], "median_log2": st["median_log2"], "wilcoxon_p": st["wilcoxon_p"], "ttest_p": st["ttest_p"],
                        })

            for m in ["wasp2_intronic", "orig"]:
                for zyg_grp in (["het", "hom_0|0", "hom_1|1"] if m == "wasp2_intronic" else ["het"]):
                    grp = per_samp_by_mode[(anchor_pos, m, zyg_grp)]
                    for comp_name, c_alt, c_ref in [
                        ("intron_constit8_unspliced_ASE", "intron_constit8_alt", "intron_constit8_ref"),
                        ("intron_all12_unspliced_ASE", "intron_all12_alt", "intron_all12_ref"),
                    ]:
                        st = run_ase_binomial_and_wilcoxon([r[c_alt] for r in grp], [r[c_ref] for r in grp])
                        test_summary_rows.append({
                            "tissue": tissue, "test": "2C_Intronic_Nascent_ASE", "anchor_pos": anchor_pos, "zyg_group": zyg_grp,
                            "mode": m, "comparison": comp_name, "n_libs": len(grp), "n_informative": st["n_samples"],
                            "n_with_skip": 0,
                            "alt_event": st["tot_alt"], "ref_event": st["tot_ref"], "alt_other": 0, "ref_other": 0,
                            "pooled_fisher_or": st["pooled_frac"], "pooled_fisher_p": st["pooled_binom_p"],
                            "cmh_or": st["cmh_or"], "cmh_ci_lo": st["cmh_ci_lo"], "cmh_ci_hi": st["cmh_ci_hi"], "cmh_p": st["cmh_p"],
                            "mean_log2": st["mean_log2"], "median_log2": st["median_log2"], "wilcoxon_p": st["wilcoxon_p"], "ttest_p": st["ttest_p"],
                        })

            ex_map = {r["lib"]: r for r in per_samp_by_mode[(anchor_pos, "wasp2_ss", "het")]}
            in_map = {r["lib"]: r for r in per_samp_by_mode[(anchor_pos, "wasp2_intronic", "het")]}
            for icomp, ia_col, ir_col in [
                ("paired_ConstitExon_vs_IntronConstit8", "intron_constit8_alt", "intron_constit8_ref"),
                ("paired_ConstitExon_vs_IntronAll12", "intron_all12_alt", "intron_all12_ref"),
            ]:
                tabs, deltas = [], []
                ex_a_sum = ex_r_sum = in_a_sum = in_r_sum = 0
                for lib, re_ in ex_map.items():
                    if lib not in in_map:
                        continue
                    ri_ = in_map[lib]
                    ea, er = re_["constit_strict_noE8E10_alt"], re_["constit_strict_noE8E10_ref"]
                    ia, ir = ri_[ia_col], ri_[ir_col]
                    if (ea + er) >= 5 and (ia + ir) >= 5:
                        ex_a_sum += ea; ex_r_sum += er; in_a_sum += ia; in_r_sum += ir
                        tabs.append([[ea, er], [ia, ir]])
                        deltas.append(math.log2((ea + 0.5) / (er + 0.5)) - math.log2((ia + 0.5) / (ir + 0.5)))
                or_cmh, ci_lo, ci_hi, p_cmh, mean_l2, med_l2, p_wil, t_p, n_tab = run_cmh_and_wilcoxon(tabs, deltas)
                or_pool, p_pool = stats.fisher_exact([[ex_a_sum, ex_r_sum], [in_a_sum, in_r_sum]]) if (ex_a_sum + ex_r_sum > 0 and in_a_sum + in_r_sum > 0) else (np.nan, np.nan)
                test_summary_rows.append({
                    "tissue": tissue, "test": "2C_Paired_Exon_vs_Intron_ASE", "anchor_pos": anchor_pos, "zyg_group": "het",
                    "mode": "wasp2_ss_vs_intronic", "comparison": icomp, "n_libs": len(ex_map), "n_informative": n_tab,
                    "n_with_skip": 0,
                    "alt_event": ex_a_sum, "ref_event": ex_r_sum, "alt_other": in_a_sum, "ref_other": in_r_sum,
                    "pooled_fisher_or": float(or_pool), "pooled_fisher_p": float(p_pool),
                    "cmh_or": or_cmh, "cmh_ci_lo": ci_lo, "cmh_ci_hi": ci_hi, "cmh_p": p_cmh,
                    "mean_log2": mean_l2, "median_log2": med_l2, "wilcoxon_p": p_wil, "ttest_p": t_p,
                })

    pd.DataFrame(marker_audit_rows).to_csv(OUT / "ws2_marker_phase_coverage_audit.tsv", sep="\t", index=False)
    pd.DataFrame(per_sample_rows).to_csv(OUT / "ws2_per_sample_haplotype_counts.tsv", sep="\t", index=False)
    ts_df = pd.DataFrame(test_summary_rows)
    ts_df.to_csv(OUT / "ws2_allelic_tests_summary.tsv", sep="\t", index=False)

    print("\n=== [WS2 KEY RESULTS: 37166897 anchor] ===")
    sub = ts_df[(ts_df["anchor_pos"] == 37166897) & (ts_df["mode"].isin(["wasp2_ss", "wasp2_intronic", "wasp2_ss_vs_intronic"])) & (ts_df["zyg_group"] == "het")]
    cols = ["tissue", "test", "comparison", "n_informative", "alt_event", "ref_event", "alt_other", "ref_other", "pooled_fisher_or", "cmh_or", "cmh_p", "mean_log2", "wilcoxon_p"]
    print(sub[cols].to_string(index=False))
    print("WS2_ALL_DONE")

if __name__ == "__main__":
    main()
