"""Build ARS-UCD1.2 cattle chromosome, gene, promoter, and exclusion BED tracks for muscle ABC."""
import collections
import gzip
import json
import subprocess
from pathlib import Path

ROOT = Path("/path/to/molecular_qtl/epigenomics/muscle_e2g")
REF = ROOT / "ref"
REF.mkdir(parents=True, exist_ok=True)

FAI = Path("/path/to/reference/Bos_taurus.ARS-UCD1.2.dna.toplevel.fa.fai")
GTF = Path("/path/to/reference/Bos_taurus.ARS-UCD1.2.104.gtf")
BLACKLIST = Path("/path/to/reference/cattle_blacklist.bed")
MUSCLE_PHE = Path("/path/to/molecular_qtl/muscle/muscle.phenotype.bed.gz")
LIVER_PHE = Path("/path/to/molecular_qtl/liver/liver.phenotype.bed.gz")
HUMAN_UBIQ = ROOT / "repos" / "ABC-Enhancer-Gene-Prediction" / "reference" / "UbiquitouslyExpressedGenes.txt"

KEEP = [str(i) for i in range(1, 30)] + ["X"]
NC_TO_SHORT = {f"NC_{37327 + i}.1": str(i) for i in range(1, 30)}
NC_TO_SHORT["NC_037357.1"] = "X"

sizes = {}
for line in FAI.read_text().splitlines():
    parts = line.split("\t")
    if parts[0] in KEEP:
        sizes[parts[0]] = int(parts[1])
assert len(sizes) == 30, f"Expected 30 chromosomes, got {len(sizes)}"

(REF / "chrom.sizes").write_text("".join(f"chr{c}\t{sizes[c]}\n" for c in KEEP))

rename_map = {
    "keep_chr": [f"chr{c}" for c in KEEP],
    "chr_lengths": {f"chr{c}": sizes[c] for c in KEEP},
    "short_to_chr": {c: f"chr{c}" for c in KEEP},
    "refseq_to_chr": {nc: f"chr{sc}" for nc, sc in NC_TO_SHORT.items()},
}
(REF / "contig_rename_map.json").write_text(json.dumps(rename_map, indent=2))

bl_rows = []
for line in BLACKLIST.read_text().splitlines():
    if not line.strip() or line.startswith("#"):
        continue
    p = line.split("\t")
    if p[0] in sizes:
        s, e = max(0, int(p[1])), min(sizes[p[0]], int(p[2]))
        if s < e:
            bl_rows.append((KEEP.index(p[0]), s, e, f"chr{p[0]}"))
bl_rows.sort()
merged_bl = []
for idx, s, e, ch in bl_rows:
    if merged_bl and merged_bl[-1][0] == ch and s <= merged_bl[-1][2]:
        merged_bl[-1][2] = max(merged_bl[-1][2], e)
    else:
        merged_bl.append([ch, s, e])
(REF / "cattle_blacklist.chr.bed").write_text("".join(f"{ch}\t{s}\t{e}\n" for ch, s, e in merged_bl))
print(f"Blacklist intervals (chr1..29,X): raw={len(bl_rows)}, merged={len(merged_bl)}")

def read_phe_genes(path):
    gids = set()
    if not path.exists():
        return gids
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t", 5)
            if len(p) >= 4:
                gids.add(p[3])
    return gids

muscle_exp = read_phe_genes(MUSCLE_PHE)
liver_exp = read_phe_genes(LIVER_PHE)
print(f"Expressed genes: muscle={len(muscle_exp):,}, liver={len(liver_exp):,}")

genes = []
symbols = set()
transcript_exons = collections.defaultdict(list)
exclude_intervals = []

def parse_attr(s):
    attr = {}
    for kv in s.strip().strip(";").split(";"):
        kv = kv.strip()
        if " " in kv:
            k, v = kv.split(" ", 1)
            attr[k] = v.strip('"')
    return attr

with open(GTF, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        chrom, feature, start1, end1, strand = p[0], p[2], int(p[3]), int(p[4]), p[6]
        if chrom not in sizes:
            continue
        c_idx = KEEP.index(chrom)
        attr = parse_attr(p[8])
        bt = attr.get("gene_biotype", "")
        if feature == "gene":
            if "gene_name" in attr:
                symbols.add(attr["gene_name"])
            if bt in ("protein_coding", "lncRNA"):
                gid = attr["gene_id"]
                s0, e0 = start1 - 1, end1
                genes.append((c_idx, s0, e0, attr.get("gene_name", gid), strand, gid, bt, chrom))
                tss = s0 if strand == "+" else e0 - 1
                exclude_intervals.append((c_idx, max(0, tss - 250), min(sizes[chrom], tss + 250)))
        elif bt == "protein_coding":
            if feature in ("CDS", "five_prime_utr", "three_prime_utr"):
                exclude_intervals.append((c_idx, max(0, start1 - 1), min(sizes[chrom], end1)))
            elif feature == "exon":
                tid = attr.get("transcript_id", "")
                if tid:
                    transcript_exons[(chrom, tid)].append((start1 - 1, end1))

n_splice = 0
for (chrom, tid), exs in transcript_exons.items():
    if len(exs) < 2:
        continue
    exs.sort()
    c_idx = KEEP.index(chrom)
    clen = sizes[chrom]
    for i, (s0, e0) in enumerate(exs):
        if i > 0:
            exclude_intervals.append((c_idx, max(0, s0 - 10), min(clen, s0 + 10)))
            n_splice += 1
        if i < len(exs) - 1:
            exclude_intervals.append((c_idx, max(0, e0 - 10), min(clen, e0 + 10)))
            n_splice += 1

exclude_intervals.sort()
merged_ex = []
for c_idx, s0, e0 in exclude_intervals:
    ch = f"chr{KEEP[c_idx]}"
    if merged_ex and merged_ex[-1][0] == ch and s0 <= merged_ex[-1][2]:
        merged_ex[-1][2] = max(merged_ex[-1][2], e0)
    else:
        merged_ex.append([ch, s0, e0])
(REF / "distal_noncoding_exclude.chr.bed").write_text("".join(f"{ch}\t{s}\t{e}\n" for ch, s, e in merged_ex))
ex_bp = sum(e - s for _, s, e in merged_ex)
print(f"Distal non-coding exclusion mask: raw={len(exclude_intervals):,} (splice={n_splice:,}), merged={len(merged_ex):,}, bp={ex_bp:,}")

sym_counts = collections.Counter(g[3] for g in genes)
genes.sort()
hdr = "#chr\tstart\tend\tname\tscore\tstrand\tEnsembl_ID\tgene_type\n"
map_rows = ["Ensembl_ID\tabc_gene_name\traw_symbol\tchr\tstart\tend\tstrand\tTSS\tgene_type\tin_muscle_qtl\tin_liver_qtl\n"]

human_ubiq = set()
if HUMAN_UBIQ.exists():
    human_ubiq = {x.strip() for x in HUMAN_UBIQ.read_text().splitlines() if x.strip()}

ubiq_bt = []
with open(REF / "CollapsedGeneBounds.bt.bed", "w") as fb, open(REF / "CollapsedGeneBounds.bt.TSS500bp.bed", "w") as ft:
    fb.write(hdr)
    ft.write(hdr)
    for _, s0, e0, raw_n, st, gid, bt, chrom in genes:
        name = raw_n if sym_counts[raw_n] == 1 else f"{raw_n}_{gid}"
        tss = s0 if st == "+" else e0 - 1
        ts = max(0, tss - 250)
        te = min(sizes[chrom], tss + 250)
        fb.write(f"chr{chrom}\t{s0}\t{e0}\t{name}\t0\t{st}\t{gid}\t{bt}\n")
        ft.write(f"chr{chrom}\t{ts}\t{te}\t{name}\t0\t{st}\t{gid}\t{bt}\n")
        in_m = int(gid in muscle_exp)
        in_l = int(gid in liver_exp)
        map_rows.append(f"{gid}\t{name}\t{raw_n}\tchr{chrom}\t{s0}\t{e0}\t{st}\t{tss}\t{bt}\t{in_m}\t{in_l}\n")
        if raw_n in human_ubiq and sym_counts[raw_n] == 1 and in_m and in_l:
            ubiq_bt.append(name)

(REF / "gene_id_name_map.tsv").write_text("".join(map_rows))
(REF / "muscle_expressed_genes.txt").write_text("\n".join(sorted(muscle_exp)) + "\n")
(REF / "UbiquitouslyExpressedGenes.bt.txt").write_text("\n".join(sorted(set(ubiq_bt))) + "\n")
print(f"Genes written={len(genes):,}; cattle-validated ubiquitous genes={len(set(ubiq_bt))}/{len(human_ubiq)}")
