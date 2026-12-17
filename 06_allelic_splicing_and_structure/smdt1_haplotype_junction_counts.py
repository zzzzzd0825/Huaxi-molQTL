"""Quantify WASP2 phased haplotype splice-junction counts and reference bias at SMDT1."""
import json, sys, glob, os
from collections import defaultdict
import numpy as np, pandas as pd
import pysam
from scipy import stats

ROOT = os.path.dirname(os.path.abspath(__file__))
REF_DONOR, SKIP_DONOR, ACCEPTOR = 113041203, 113041132, 113042974
LEAD = 113043067
MINQ = 20

def junctions(read):
    pos = read.reference_start
    for op, ln in read.cigartuples or []:
        if op == 3:
            yield (pos, pos + ln)
        if op in (0, 2, 3, 7, 8):
            pos += ln

def base_at(read, pos0):
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if rp == pos0:
            if read.query_qualities is not None and read.query_qualities[qp] < MINQ:
                return None
            return read.query_sequence[qp]
    return None

BAMDIR = os.environ.get("BAMDIR", "bam")
TAG = os.environ.get("TAG", BAMDIR)
LEAD_ONLY = os.environ.get("LEAD_ONLY") == "1"

def ref_bias(tissue):
    d = os.path.join(ROOT, tissue)
    samples = open(os.path.join(d, "vcf_samples.txt")).read().split()
    gt = pd.read_csv(os.path.join(d, "smdt1_phased_gt.tsv"), sep="\t", header=None)
    gt.columns = ["chrom", "pos", "ref", "alt"] + samples
    m = pd.read_csv(os.path.join(d, "dna2rna.txt"), sep="\t", header=None, names=["chip", "bam"])
    m["lib"] = m.bam.str.rsplit("/", n=1).str[1].str.replace(".sort.bam", "", regex=False)
    out = []
    for r in m.itertuples(index=False):
        bam = os.path.join(d, BAMDIR, r.lib + ".bam")
        if r.chip not in samples or not os.path.exists(bam): continue
        with pysam.AlignmentFile(bam) as f:
            for s in gt.itertuples(index=False):
                g = gt.loc[gt.pos == s.pos, r.chip].iloc[0]
                if g not in ("0|1", "1|0") or (LEAD_ONLY and s.pos != LEAD): continue
                seen = {}
                for col in f.pileup("5", s.pos - 1, s.pos, truncate=True, min_base_quality=MINQ, stepper="nofilter", ignore_orphans=False):
                    for pr in col.pileups:
                        a = pr.alignment
                        if pr.is_del or pr.is_refskip or a.is_secondary or a.is_supplementary or a.mapping_quality < 30: continue
                        seen[a.query_name] = a.query_sequence[pr.query_position]
                ref_n = sum(b == s.ref for b in seen.values()); alt_n = sum(b == s.alt for b in seen.values())
                out.append(dict(tissue=tissue, lib=r.lib, pos=int(s.pos), ref_count=ref_n, alt_count=alt_n))
    return pd.DataFrame(out)

def run(tissue):
    d = os.path.join(ROOT, tissue)
    samples = open(os.path.join(d, "vcf_samples.txt")).read().split()
    gt = pd.read_csv(os.path.join(d, "smdt1_phased_gt.tsv"), sep="\t", header=None)
    gt.columns = ["chrom", "pos", "ref", "alt"] + samples
    m = pd.read_csv(os.path.join(d, "dna2rna.txt"), sep="\t", header=None, names=["chip", "bam"])
    m["lib"] = m.bam.str.rsplit("/", n=1).str[1].str.replace(".sort.bam", "", regex=False)
    rows, audit = [], []
    for r in m.itertuples(index=False):
        if r.chip not in samples:
            audit.append(dict(lib=r.lib, status="chip_not_in_vcf")); continue
        snps = []
        for s in gt.itertuples(index=False):
            g = gt.loc[gt.pos == s.pos, r.chip].iloc[0]
            if g in ("0|1", "1|0") and not (LEAD_ONLY and s.pos != LEAD):
                h1 = s.ref if g[0] == "0" else s.alt; h2 = s.alt if g[0] == "0" else s.ref
                snps.append((int(s.pos) - 1, h1, h2, int(s.pos)))
        lead_g = gt.loc[gt.pos == LEAD, r.chip].iloc[0]
        if not snps:
            audit.append(dict(lib=r.lib, status="no_heterozygous_gene_snp", lead_gt=lead_g)); continue
        bam = os.path.join(d, BAMDIR, r.lib + ".bam")
        if not os.path.exists(bam):
            audit.append(dict(lib=r.lib, status="bam_missing", lead_gt=lead_g)); continue
        frags = defaultdict(lambda: dict(j=set(), h=set(), bad=0))
        with pysam.AlignmentFile(bam) as f:
            for rd in f.fetch(until_eof=True):
                if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.mapping_quality < 30:
                    continue
                fr = frags[rd.query_name]
                for j in junctions(rd):
                    if j == (REF_DONOR, ACCEPTOR): fr["j"].add("ref")
                    elif j == (SKIP_DONOR, ACCEPTOR): fr["j"].add("skip")
                for p0, h1, h2, _ in snps:
                    b = base_at(rd, p0)
                    if b is None: continue
                    if b == h1: fr["h"].add(1)
                    elif b == h2: fr["h"].add(2)
                    else: fr["bad"] += 1
        c = defaultdict(int); dropped = defaultdict(int)
        for fr in frags.values():
            if len(fr["j"]) != 1: continue
            if fr["bad"]: dropped["neither_allele"] += 1; continue
            if len(fr["h"]) != 1:
                if len(fr["h"]) > 1: dropped["haplotype_conflict"] += 1
                continue
            c[(next(iter(fr["h"])), next(iter(fr["j"])))] += 1
        lead_hap = None
        if lead_g in ("0|1", "1|0"):
            lead_hap = 1 if lead_g[0] == "1" else 2
        rows.append(dict(tissue=tissue, lib=r.lib, chip=r.chip, lead_gt=lead_g, het_snps=";".join(str(x[3]) for x in snps),
                         h1_ref=c[(1, "ref")], h1_skip=c[(1, "skip")], h2_ref=c[(2, "ref")], h2_skip=c[(2, "skip")],
                         A_haplotype=lead_hap, dropped_conflict=dropped["haplotype_conflict"], dropped_neither=dropped["neither_allele"]))
        audit.append(dict(lib=r.lib, status="counted", lead_gt=lead_g, n_het=len(snps)))
    return pd.DataFrame(rows), pd.DataFrame(audit)

def test(t):
    h = t[t.A_haplotype.notna()].copy()
    h["A_skip"] = np.where(h.A_haplotype == 1, h.h1_skip, h.h2_skip); h["A_ref"] = np.where(h.A_haplotype == 1, h.h1_ref, h.h2_ref)
    h["G_skip"] = np.where(h.A_haplotype == 1, h.h2_skip, h.h1_skip); h["G_ref"] = np.where(h.A_haplotype == 1, h.h2_ref, h.h1_ref)
    h["n"] = h[["A_skip", "A_ref", "G_skip", "G_ref"]].sum(1)
    use = h[(h.A_skip + h.A_ref >= 1) & (h.G_skip + h.G_ref >= 1)].copy()
    res = dict(lead_heterozygotes=int(len(h)), with_informative_reads_on_both_haplotypes=int(len(use)),
               total_fragments=int(use.n.sum()))
    if len(use) < 5:
        res["note"] = "too few informative heterozygotes"; return res, use
    A_s, A_r, G_s, G_r = (use[c].sum() for c in ["A_skip", "A_ref", "G_skip", "G_ref"])
    res.update(pooled_A_skip_fraction=float(A_s / (A_s + A_r)), pooled_G_skip_fraction=float(G_s / (G_s + G_r)),
               pooled_counts=dict(A_skip=int(A_s), A_ref=int(A_r), G_skip=int(G_s), G_ref=int(G_r)))
    tables = [np.array([[x.A_skip, x.A_ref], [x.G_skip, x.G_ref]]) for x in use.itertuples()]
    from statsmodels.stats.contingency_tables import StratifiedTable
    s = StratifiedTable([tb + 0.0 for tb in tables])
    res.update(MH_odds_ratio_A_vs_G_skip=float(s.oddsratio_pooled), MH_OR_95CI=[float(x) for x in s.oddsratio_pooled_confint()],
               CMH_P=float(s.test_null_odds(correction=True).pvalue), Breslow_Day_homogeneity_P=float(s.test_equal_odds().pvalue))
    lo = np.log((use.A_skip + .5) / (use.A_ref + .5)) - np.log((use.G_skip + .5) / (use.G_ref + .5))
    res.update(per_individual_median_logOR=float(np.median(lo)), frac_individuals_A_lower=float((lo < 0).mean()),
               Wilcoxon_P=float(stats.wilcoxon(lo).pvalue), sign_test_P=float(stats.binomtest(int((lo < 0).sum()), int((lo != 0).sum())).pvalue))
    return res, use

if __name__ == "__main__":
    out = {"bam_set": BAMDIR, "lead_only": LEAD_ONLY}
    for tissue in ["muscle", "liver"]:
        t, a = run(tissue)
        t.to_csv(os.path.join(ROOT, "%s_%s_haplotype_junction_counts.tsv" % (tissue, TAG)), sep="\t", index=False)
        a.to_csv(os.path.join(ROOT, "%s_%s_audit.tsv" % (tissue, TAG)), sep="\t", index=False)
        r, use = test(t)
        r["audit_status_counts"] = a.status.value_counts().to_dict()
        rb = ref_bias(tissue)
        rb.to_csv(os.path.join(ROOT, "%s_%s_reference_bias.tsv" % (tissue, TAG)), sep="\t", index=False)
        bias = {}
        for pos, g in rb.groupby("pos"):
            R, A_ = int(g.ref_count.sum()), int(g.alt_count.sum())
            bias[str(pos)] = dict(heterozygotes=int(len(g)), ref=R, alt=A_, ref_fraction=(R / (R + A_)) if R + A_ else None,
                                  binomial_P=float(stats.binomtest(R, R + A_).pvalue) if R + A_ else None)
        r["reference_bias_at_heterozygous_SNPs"] = bias
        out[tissue] = r
        print(tissue, json.dumps(r, indent=1), flush=True)
    json.dump(out, open(os.path.join(ROOT, "ALLELIC_SPLICING_RESULT_%s.json" % TAG), "w"), indent=1)
