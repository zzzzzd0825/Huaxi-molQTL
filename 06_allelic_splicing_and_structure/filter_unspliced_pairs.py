"""Pre-filter strictly unspliced primary read pairs overlapping LAP3 introns for WASP2 ASE."""
import collections, sys, pysam

in_bam, out_bam = sys.argv[1], sys.argv[2]
GENE_S, GENE_E = 37140751, 37166191

bad_qn = set()
good_reads = []
with pysam.AlignmentFile(in_bam, "rb") as fin:
    hdr = fin.header
    for r in fin.fetch(until_eof=True):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_qcfail or r.is_duplicate:
            continue
        if any(op == 3 for op, _ in (r.cigartuples or [])):
            bad_qn.add(r.query_name)
            continue
        if r.reference_end <= GENE_S or r.reference_start >= GENE_E:
            continue
        good_reads.append(r)
    q_counts = collections.Counter(r.query_name for r in good_reads if r.query_name not in bad_qn)
    with pysam.AlignmentFile(out_bam, "wb", header=hdr) as fout:
        for r in good_reads:
            if q_counts[r.query_name] == 2:
                fout.write(r)
