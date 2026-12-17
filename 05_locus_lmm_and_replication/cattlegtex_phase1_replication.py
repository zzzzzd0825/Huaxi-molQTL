"""Genome-wide CattleGTEx Phase 1 replication across shared RNA modalities."""
import base64, concurrent.futures, glob, gzip, io, json, os, re, subprocess, sys, tarfile, time
for k in ['OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS']:
    os.environ[k] = '1'
from pathlib import Path
import numpy as np
import pandas as pd
import pysam
from scipy.stats import false_discovery_control, pearsonr, spearmanr

t0 = time.time()
P = Path('/path/to/huaxi-molqtl')
Q = P / 'replication/cattlegtex'
FA_PATH = '/path/to/reference/Bos_taurus.ARS-UCD1.2.dna.toplevel.fa'

def stable(value):
    return re.sub(r'\.(\d+)(?=$|[|_])', '', str(value))

rows = []
skipped_keys = []
for tissue in ['liver', 'muscle']:
    groups = pd.read_pickle(P / 'joint_mapping' / tissue / 'groups.pkl')
    for q in ['eQTL', 'exonQTL', 'isoQTL', 'sQTL', 'stQTL', 'apaQTL']:
        path = P / 'inputs' / tissue / q / f'{tissue}.{q}.molGene.txt'
        tab = pd.read_csv(path, sep='\t')
        tab['feature_id'] = tab.phe_id.astype(str).map(stable)
        mapping = {stable(i.split('|', 1)[1]): stable(g) for i, g in groups.items() if i.startswith(q + '|')}
        tab['gene_id'] = tab.feature_id.map(mapping).fillna('')
        for r in tab.to_dict('records'):
            feature = r['feature_id']
            gene = r['gene_id']
            if not gene:
                mg_re = re.search(r'ENSBTAG\d+', feature)
                gene = mg_re.group(0) if mg_re else ''
            if q in ['eQTL', 'stQTL']:
                key = gene or feature
            elif q == 'isoQTL':
                mt = re.search(r'ENSBTAT\d+', feature)
                key = mt.group() if mt else ''
            elif q == 'apaQTL':
                mt = re.search(r'ENSBTAT\d+', feature)
                key = (mt.group() + '|' + gene) if (mt and gene) else ''
            elif q == 'exonQTL':
                key = f"{gene}|{int(r['phe_chr'])}:{int(r['phe_from'])}:{int(r['phe_to'])}" if gene else ''
            else:
                m = re.search(r'(?:__|^)(?:chr)?(\d+)_(\d+)_(\d+)_clu', feature)
                key = f"{gene}|{m[1]}:{m[2]}:{m[3]}" if m else ''
            if not key:
                skipped_keys.append(f"{tissue}:{q}:{feature}")
                continue
            rows.append({
                'tissue': tissue,
                'local_qtl': q,
                'external_qtl': {'exonQTL': 'eeQTL', 'apaQTL': '3aQTL'}.get(q, q),
                'gene_id': gene,
                'feature_id': feature,
                'feature_key': key,
                'local_lead': str(r['var_id']),
                'local_P': float(r['nom_pval']),
                'local_slope_unaligned': float(r['slope']),
                'local_qval': float(r['qval']),
                'local_chr': int(r['var_chr']),
                'local_position1': int(r['var_from']),
            })

cand = pd.DataFrame(rows).reset_index(drop=True)
cand['local_row'] = cand.index
print(f"[stage1] Loaded {len(cand)} genome-wide molGene rows (skipped_keys={len(skipped_keys)}) in {time.time()-t0:.1f}s", file=sys.stderr, flush=True)

def load_bim_subset(args):
    tissue, wanted = args
    pre = Path('/path/to/molecular_qtl') / tissue / (tissue + '.bim')
    bim = pd.read_csv(pre, sep=r'\s+', header=None, names=['chr','variant','cm','pos','A1','A2'], dtype={'chr':str,'variant':str,'pos':int,'A1':str,'A2':str})
    bim['index_in_bed'] = np.arange(len(bim))
    sub = bim[bim.variant.isin(wanted)]
    assert len(sub) == len(wanted), (tissue, len(sub), len(wanted))
    return tissue, sub.to_dict('records')

with concurrent.futures.ProcessPoolExecutor(max_workers=2) as ex:
    bim_res = list(ex.map(load_bim_subset, [
        ('liver', set(cand.loc[cand.tissue == 'liver', 'local_lead'])),
        ('muscle', set(cand.loc[cand.tissue == 'muscle', 'local_lead'])),
    ]))

bim_lookup = {}
for tissue, recs in bim_res:
    for r in recs:
        bim_lookup[(tissue, r['variant'])] = r

cand['A1'] = [bim_lookup[(r.tissue, r.local_lead)]['A1'] for r in cand.itertuples()]
cand['A2'] = [bim_lookup[(r.tissue, r.local_lead)]['A2'] for r in cand.itertuples()]
cand['local_counted_allele'] = cand['A1']
cand['local_allele_pair'] = ['/'.join(sorted([a1, a2])) for a1, a2 in zip(cand['A1'], cand['A2'])]
print(f"[stage1b] Mapped PLINK1.9 BIM alleles for {len(bim_lookup)} unique (tissue, lead) sites in {time.time()-t0:.1f}s", file=sys.stderr, flush=True)

def feature_matches(qtl, ph, feature_key):
    ph = re.sub(r'\.(\d+)(?=$|[|_])', '', ph)
    if qtl in ['eQTL', 'stQTL']:
        return ph == feature_key
    if qtl == 'isoQTL':
        m = re.search(r'ENSBTAT\d+', ph)
        return bool(m and m.group() == feature_key)
    if qtl == '3aQTL':
        tx = re.search(r'ENSBTAT\d+', ph)
        gene = re.search(r'ENSBTAG\d+', ph)
        return bool(tx and gene and (tx.group() + '|' + gene.group() == feature_key))
    if qtl == 'eeQTL':
        m = re.search(r'(ENSBTAG\d+)_(?:chr)?(\d+)_(\d+):(\d+)', ph)
        return bool(m and f'{m[1]}|{m[2]}:{m[3]}:{m[4]}' == feature_key)
    if qtl == 'sQTL':
        m = re.search(r'^(?:chr)?(\d+):(\d+):(\d+):', ph)
        return bool(m and f'{m[1]}:{m[2]}:{m[3]}' == feature_key.split('|', 1)[1])
    return False

def scan_one_archive(args):
    tissue, qtl, sub_records = args
    began = time.time()
    F = Q / 'cattlegtex_phase1/downloads/Molecular QTLs/Single-Tissue cis-QTL Data' / qtl / (tissue.capitalize() + '.tar.gz')
    assert F.exists() and F.with_name(F.name + '.verified.json').exists(), str(F)
    variants = {}
    wanted_chr = set()
    by_row = {}
    for r in sub_records:
        idx = r['local_row']
        by_row[idx] = r
        wanted_chr.add(str(r['local_chr']))
        a1, a2 = r['local_allele_pair'].split('/')
        variants.setdefault(f"{r['local_chr']}_{r['local_position1']}_{a1}_{a2}", []).append(idx)
        variants.setdefault(f"{r['local_chr']}_{r['local_position1']}_{a2}_{a1}", []).append(idx)
    matched = []
    members_read = 0
    rows_scanned = 0
    with tarfile.open(F, 'r|gz') as outer:
        for member in outer:
            if not member.isfile() or 'nominal' not in member.name:
                continue
            raw = io.BufferedReader(outer.extractfile(member))
            mode = 'r|gz' if raw.peek(2)[:2] == b'\x1f\x8b' else 'r|'
            with tarfile.open(fileobj=raw, mode=mode) as inner:
                for item in inner:
                    if not item.isfile():
                        continue
                    mm = re.search(r'cis_qtl_pairs\.(\d+)\.', item.name)
                    assert mm, item.name
                    if mm.group(1) not in wanted_chr:
                        continue
                    members_read += 1
                    z = io.BufferedReader(inner.extractfile(item))
                    z = gzip.GzipFile(fileobj=z) if z.peek(2)[:2] == b'\x1f\x8b' else z
                    with io.TextIOWrapper(z, encoding='utf-8') as stream:
                        header = stream.readline().rstrip('\n\r').split('\t')
                        assert header[:2] == ['pheno_id', 'variant_id'], header
                        for line in stream:
                            rows_scanned += 1
                            first = line.split('\t', 2)
                            if len(first) < 3:
                                continue
                            cand_idxs = variants.get(first[1])
                            if not cand_idxs:
                                continue
                            ph0 = first[0]
                            vals = None
                            for idx in cand_idxs:
                                r = by_row[idx]
                                if not feature_matches(qtl, ph0, r['feature_key']):
                                    continue
                                if vals is None:
                                    vals = dict(zip(header, line.rstrip('\n\r').split('\t')))
                                matched.append({
                                    'local_row': int(idx),
                                    'pheno_id': vals['pheno_id'],
                                    'variant_id': vals['variant_id'],
                                    'af': float(vals['af']),
                                    'beta_g1': float(vals['beta_g1']),
                                    'beta_se_g1': float(vals['beta_se_g1']),
                                    'pval_g1': float(vals['pval_g1']),
                                })
    return {
        'tissue': tissue,
        'external_qtl': qtl,
        'eligible': len(sub_records),
        'members_read': members_read,
        'rows_scanned': rows_scanned,
        'matched_count': len(matched),
        'seconds': round(time.time() - began, 2),
        'matched': matched,
    }

tasks = []
for (tissue, qtl), grp in cand.groupby(['tissue', 'external_qtl']):
    tasks.append((tissue, qtl, grp[['local_row', 'local_chr', 'local_position1', 'local_allele_pair', 'feature_key']].to_dict('records')))
size_order = {'eeQTL': 0, 'sQTL': 1, 'eQTL': 2, 'isoQTL': 3, 'stQTL': 4, '3aQTL': 5}
tasks.sort(key=lambda x: size_order.get(x[1], 9))

scan_summaries = []
all_matches = []
with concurrent.futures.ProcessPoolExecutor(max_workers=6) as ex:
    futs = [ex.submit(scan_one_archive, t) for t in tasks]
    for fut in concurrent.futures.as_completed(futs):
        res = fut.result()
        m = res.pop('matched')
        all_matches.extend(m)
        scan_summaries.append(res)
        print(f"[stage2] Finished {res['tissue']}_{res['external_qtl']}: eligible={res['eligible']} raw_matched={res['matched_count']} ({res['seconds']}s)", file=sys.stderr, flush=True)

match_df = pd.DataFrame(all_matches)
assert not match_df.duplicated(['local_row', 'pheno_id', 'variant_id']).any()

grouped = {}
for m in all_matches:
    grouped.setdefault(m['local_row'], []).append(m)

matched_tvars = {(cand.at[idx, 'tissue'], cand.at[idx, 'local_lead']) for idx, ml in grouped.items() if len(ml) >= 1}
fa = pysam.FastaFile(FA_PATH)
vcf_verified = 0
bed_sample_checked = 0
for tissue in ['liver', 'muscle']:
    t_vars = sorted([v for (tt, v) in matched_tvars if tt == tissue])
    pre = Path('/path/to/molecular_qtl') / tissue / tissue
    with pysam.VariantFile(str(pre) + '.vcf.gz', drop_samples=True) as vcf_fast:
        for vid in t_vars:
            b = bim_lookup[(tissue, vid)]
            ch, pos = str(b['chr']), int(b['pos'])
            recs = [v for v in vcf_fast.fetch(ch, pos - 1, pos) if v.pos == pos]
            assert len(recs) == 1, (tissue, vid, len(recs))
            v = recs[0]
            assert sorted([b['A1'], b['A2']]) == sorted([v.ref, *v.alts])
            assert b['A1'] == v.alts[0], (tissue, vid, b['A1'], v.alts[0])
            ref_base = fa.fetch(ch, pos - 1, pos).upper()
            assert ref_base in [b['A1'], b['A2']]
            vcf_verified += 1

    step = max(1, len(t_vars) // 250)
    spot_vars = t_vars[::step][:250]
    fam = pd.read_csv(str(pre) + '.fam', sep=r'\s+', header=None, dtype=str)
    ids = fam.iloc[:, 1].tolist()
    stride = (len(ids) + 3) // 4
    with open(str(pre) + '.bed', 'rb') as bed, pysam.VariantFile(str(pre) + '.vcf.gz') as vcf_full:
        assert bed.read(3) == b'\x6c\x1b\x01'
        for vid in spot_vars:
            b = bim_lookup[(tissue, vid)]
            ch, pos = str(b['chr']), int(b['pos'])
            bed.seek(3 + int(b['index_in_bed']) * stride)
            raw = np.frombuffer(bed.read(stride), dtype=np.uint8)
            bits = ((raw[:, None] >> np.array([0, 2, 4, 6])) & 3).reshape(-1)[:len(ids)]
            A1_dos = np.array([2, np.nan, 1, 0])[bits]
            v = [x for x in vcf_full.fetch(ch, pos - 1, pos) if x.pos == pos][0]
            alt_dos = np.array([sum(v.samples[s].get('GT')) if v.samples[s].get('GT') and None not in v.samples[s].get('GT') else np.nan for s in ids])
            mismatch = int(np.sum(~np.isclose(A1_dos, alt_dos, equal_nan=True)))
            assert mismatch == 0, (tissue, vid, mismatch)
            bed_sample_checked += 1

print(f"[stage3] Verified {vcf_verified} matched (tissue, variant) sites against VCF+FASTA and {bed_sample_checked} full BED/VCF genotype matrices (0 mismatches) in {time.time()-t0:.1f}s", file=sys.stderr, flush=True)

n_cand = len(cand)
status_arr = ['no_exact_feature_variant_pair'] * n_cand
pub_var = [''] * n_cand
pub_feat = [''] * n_cand
pub_allele = [''] * n_cand
pub_P = np.full(n_cand, np.nan)
pub_b_un = np.full(n_cand, np.nan)
pub_se = np.full(n_cand, np.nan)
pub_af = np.full(n_cand, np.nan)
pub_b_al = np.full(n_cand, np.nan)
dir_conc = [None] * n_cand
n_raw_m = np.zeros(n_cand, dtype=int)

for idx, ml in grouped.items():
    n_raw_m[idx] = len(ml)
    if len(ml) == 1:
        h = ml[0]
        tok = str(h['variant_id']).split('_')
        a1 = cand.at[idx, 'A1']
        a2 = cand.at[idx, 'A2']
        assert len(tok) == 4 and sorted([tok[2], tok[3]]) == sorted([a1, a2])
        counted = tok[2]
        sign = 1.0 if counted == a1 else -1.0
        bal = sign * h['beta_g1']
        bsl = cand.at[idx, 'local_slope_unaligned']
        status_arr[idx] = 'exact_feature_and_allele_pair_tested'
        pub_var[idx] = h['variant_id']
        pub_feat[idx] = h['pheno_id']
        pub_allele[idx] = counted
        pub_P[idx] = h['pval_g1']
        pub_b_un[idx] = h['beta_g1']
        pub_se[idx] = h['beta_se_g1']
        pub_af[idx] = h['af']
        pub_b_al[idx] = bal
        dir_conc[idx] = bool(np.sign(bal) == np.sign(bsl)) if bal != 0.0 else False
    else:
        status_arr[idx] = 'multiple_public_records'

cand['matched_records'] = n_raw_m
cand['status'] = status_arr
cand['public_variant'] = pub_var
cand['public_feature'] = pub_feat
cand['public_counted_allele'] = pub_allele
cand['public_nominal_P'] = pub_P
cand['public_beta_unaligned'] = pub_b_un
cand['public_beta_se'] = pub_se
cand['public_af'] = pub_af
cand['public_beta_aligned'] = pub_b_al
cand['direction_concordant'] = dir_conc

cand['public_BH_within_stratum'] = np.nan
for (tt, qq), grp in cand.groupby(['tissue', 'local_qtl']):
    tmask = grp['public_nominal_P'].notna()
    if tmask.sum() > 0:
        t_idx = grp.index[tmask]
        cand.loc[t_idx, 'public_BH_within_stratum'] = false_discovery_control(cand.loc[t_idx, 'public_nominal_P'].to_numpy(float), method='bh')

qvalue_rbin = None
for rbin in sorted(glob.glob('/path/to/conda/envs/*/bin/Rscript')) + ['/usr/bin/Rscript']:
    if os.path.exists(rbin):
        chk = subprocess.run([rbin, '-e', "cat(requireNamespace('qvalue', quietly=TRUE))"], capture_output=True, text=True)
        if chk.returncode == 0 and 'TRUE' in chk.stdout:
            qvalue_rbin = rbin
            break
print(f"[stage4] Official Bioconductor qvalue Rscript: {qvalue_rbin}", file=sys.stderr, flush=True)

def compute_official_pi1(pvals_dict):
    if not qvalue_rbin:
        return {k: None for k in pvals_dict}
    r_code = (
        "suppressPackageStartupMessages(library(qvalue));"
        "lines <- readLines(file('stdin'));"
        "for (ln in lines) {"
        "  if (!nzchar(ln)) next;"
        "  parts <- strsplit(ln, '\t')[[1]];"
        "  nm <- parts[1]; pv <- as.numeric(strsplit(parts[2], ',')[[1]]);"
        "  pi1 <- tryCatch(1 - qvalue::pi0est(pv)$pi0, error=function(e) 1 - qvalue::pi0est(pv, lambda=0.5)$pi0);"
        "  cat(sprintf('%s\t%.6f\n', nm, pi1));"
        "}"
    )
    inp = "\n".join(f"{k}\t" + ",".join(f"{x:.8g}" for x in v) for k, v in pvals_dict.items() if len(v) >= 10)
    res = subprocess.run([qvalue_rbin, '-e', r_code], input=inp, capture_output=True, text=True)
    out = {k: None for k in pvals_dict}
    if res.returncode == 0:
        for ln in res.stdout.strip().splitlines():
            if '\t' in ln:
                nm, val = ln.split('\t', 1)
                out[nm] = round(float(val), 4)
    return out

p_groups = {
    'overall': cand.loc[cand.status == 'exact_feature_and_allele_pair_tested', 'public_nominal_P'].to_numpy(float),
    'liver': cand.loc[(cand.tissue == 'liver') & (cand.status == 'exact_feature_and_allele_pair_tested'), 'public_nominal_P'].to_numpy(float),
    'muscle': cand.loc[(cand.tissue == 'muscle') & (cand.status == 'exact_feature_and_allele_pair_tested'), 'public_nominal_P'].to_numpy(float),
}
for q in ['eQTL', 'exonQTL', 'isoQTL', 'sQTL', 'stQTL', 'apaQTL']:
    p_groups[q] = cand.loc[(cand.local_qtl == q) & (cand.status == 'exact_feature_and_allele_pair_tested'), 'public_nominal_P'].to_numpy(float)
    for tissue in ['liver', 'muscle']:
        p_groups[f"{tissue}_{q}"] = cand.loc[(cand.tissue == tissue) & (cand.local_qtl == q) & (cand.status == 'exact_feature_and_allele_pair_tested'), 'public_nominal_P'].to_numpy(float)

pi1_map = compute_official_pi1(p_groups)

def summarize_subset(sub, name):
    tested = sub[sub['status'] == 'exact_feature_and_allele_pair_tested']
    nt = len(tested)
    n_multi = int((sub['status'] == 'multiple_public_records').sum())
    n_abs = int((sub['status'] == 'no_exact_feature_variant_pair').sum())
    if nt == 0:
        return {'name': name, 'total_sig_features': len(sub), 'tested_pairs': 0}
    b1 = tested['local_slope_unaligned'].to_numpy(float)
    b2 = tested['public_beta_aligned'].to_numpy(float)
    pv = tested['public_nominal_P'].to_numpy(float)
    conc = tested['direction_concordant'].eq(True).to_numpy()
    bh_s = (tested['public_BH_within_stratum'] <= 0.05).to_numpy()
    nom_05 = (pv < 0.05)
    pr, pr_p = pearsonr(b1, b2)
    sr, sr_p = spearmanr(b1, b2)
    n_conc = int(conc.sum())
    n_bh = int(bh_s.sum())
    n_bh_conc = int((bh_s & conc).sum())
    n_nom_conc = int((nom_05 & conc).sum())
    return {
        'name': name,
        'total_sig_features': int(len(sub)),
        'tested_pairs': int(nt),
        'multiple_public_records': n_multi,
        'absent_pairs': n_abs,
        'direction_concordant_all_tested': n_conc,
        'direction_concordant_all_tested_pct': round(100.0 * n_conc / nt, 2),
        'replicated_BH05': n_bh,
        'replicated_BH05_pct': round(100.0 * n_bh / nt, 2),
        'replicated_BH05_and_concordant': n_bh_conc,
        'replicated_BH05_and_concordant_pct': round(100.0 * n_bh_conc / nt, 2),
        'direction_concordant_among_BH05_pct': round(100.0 * n_bh_conc / max(n_bh, 1), 2),
        'nominal_P05_and_concordant': n_nom_conc,
        'nominal_P05_and_concordant_pct': round(100.0 * n_nom_conc / nt, 2),
        'pearson_r': round(float(pr), 4),
        'pearson_P': float(pr_p),
        'spearman_rho': round(float(sr), 4),
        'spearman_P': float(sr_p),
        'official_qvalue_pi1': pi1_map.get(name),
    }

summaries = {
    'qvalue_rscript': qvalue_rbin,
    'overall_all_6_modalities': summarize_subset(cand, 'overall'),
    'liver_all_6_modalities': summarize_subset(cand[cand.tissue == 'liver'], 'liver'),
    'muscle_all_6_modalities': summarize_subset(cand[cand.tissue == 'muscle'], 'muscle'),
    'by_modality_pooled': {},
    'by_tissue_and_modality': [],
}
for q in ['eQTL', 'exonQTL', 'isoQTL', 'sQTL', 'stQTL', 'apaQTL']:
    summaries['by_modality_pooled'][q] = summarize_subset(cand[cand.local_qtl == q], q)
    for tissue in ['liver', 'muscle']:
        s_row = summarize_subset(cand[(cand.tissue == tissue) & (cand.local_qtl == q)], f"{tissue}_{q}")
        s_row['tissue'] = tissue
        s_row['local_qtl'] = q
        summaries['by_tissue_and_modality'].append(s_row)

out_dir = Path('/path/to/huaxi-molqtl/outputs/cattlegtex_genomewide_replication')
out_dir.mkdir(parents=True, exist_ok=True)
cand.to_csv(out_dir / 'genomewide_cattlegtex_replication.tsv.gz', sep='\t', index=False, float_format='%.12g', compression='gzip')
summary_out = {
    'total_seconds': round(time.time() - t0, 2),
    'skipped_keys_count': len(skipped_keys),
    'vcf_fasta_sites_verified': vcf_verified,
    'bed_vcf_full_sample_matrices_verified': bed_sample_checked,
    'scan_summaries': scan_summaries,
    'summaries': summaries,
}
(out_dir / 'genomewide_cattlegtex_replication_summary.json').write_text(
    json.dumps(summary_out, indent=2), encoding='utf-8'
)
print('CATTLEGTEX_REPLICATION_DONE', len(cand), round(time.time() - t0, 2))
