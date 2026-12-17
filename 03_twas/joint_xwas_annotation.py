"""Build cross-modality S-PrediXcan feature annotations across seven RNA phenotypes."""
import os
from pathlib import Path
import csv
import re
import sqlite3
import json

P = Path(os.environ["HUAXI_PROJECT_ROOT"])
O = P / "twas/joint_xwas"
genes = {}
tx = {}
with open(
    (os.environ["HUAXI_WORKSPACE_ROOT"] + "/reference/Bos_taurus.ARS-UCD1.2.104.gtf")
) as h:
    for line in h:
        if line.startswith("#"):
            continue
        c = line.rstrip().split("\t")
        if c[2] not in ("gene", "transcript"):
            continue
        a = dict(re.findall(r'(\w+) "([^"]+)"', c[8]))
        g = a.get("gene_id", "").split(".")[0]
        if c[2] == "gene":
            genes[g] = (a.get("gene_name", g), c[0], c[3], c[4], c[6])
        elif "transcript_id" in a:
            tx[a["transcript_id"].split(".")[0]] = g
rows = []
audit = []
for d in sorted((P / "twas/results").glob("*/*")):
    fs = sorted(d.glob("*.csv"))
    if not fs:
        continue
    t, q = d.parent.name, d.name
    ids = [r["gene"] for r in csv.DictReader(open(fs[0]))]
    dbs = list((P / "twas_models_filtered" / t / q).glob("*_filtered.db"))
    if len(dbs) != 1:
        raise RuntimeError((t, q, dbs))
    con = sqlite3.connect(dbs[0].as_uri() + "?mode=ro", uri=True)
    modelids = {r[0] for r in con.execute("SELECT DISTINCT gene FROM weights")}
    con.close()
    audit.append(
        dict(
            tissue=t,
            qtl=q,
            db=str(dbs[0]),
            n_result_ids=len(ids),
            n_weight_ids=len(modelids),
            n_result_ids_missing_weights=len(set(ids) - modelids),
        )
    )
    for pid in ids:
        m = re.search(r"ENSBTAG\d+", pid)
        g = m.group(0) if m else tx.get(pid.split(".")[0], "")
        info = genes.get(g, ("", "", "", "", ""))
        rows.append(
            [
                t,
                {"eeQTL": "exonQTL", "splice": "sQTL"}.get(q, q),
                pid,
                g,
                *info,
                "embedded_gene" if m else "GTF_transcript" if g else "unresolved",
                pid in modelids,
            ]
        )
with open(O / "phenotype_gene_annotation.tsv", "w") as h:
    w = csv.writer(h, delimiter="\t")
    w.writerow(
        [
            "tissue",
            "qtl",
            "phe_id",
            "mapped_gene_id",
            "gene_symbol",
            "gene_chr",
            "gene_start",
            "gene_end",
            "gene_strand",
            "gene_mapping_method",
            "weight_identity_present",
        ]
    )
    w.writerows(rows)
(O / "predictdb_identity_audit.json").write_text(json.dumps(audit, indent=2))
assert all(r["n_result_ids_missing_weights"] == 0 for r in audit)
print(json.dumps(audit))
