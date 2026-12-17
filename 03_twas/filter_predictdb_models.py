#!/usr/bin/env python3
"""Filter PredictDB SQLite prediction models by cross-validation performance and QC criteria."""
import argparse
import csv
import json
import sqlite3
from contextlib import closing
from datetime import datetime, timezone
from pathlib import Path

P_THRESHOLD = 0.05
RHO_THRESHOLD = 0.1

def quote(identifier: str) -> str:
    return '"' + identifier.replace('"', '""') + '"'

def table_sql(connection: sqlite3.Connection, table: str) -> str:
    row = connection.execute(
        "select sql from sqlite_master where type = 'table' and name = ?", (table,)
    ).fetchone()
    if not row or not row[0]:
        raise ValueError(f"source database has no table: {table}")
    return row[0]

def filter_model(source: Path, destination: Path) -> dict:
    source = Path(source).resolve()
    destination = Path(destination)
    if destination.exists():
        raise FileExistsError(f"refusing to overwrite existing output: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)

    with closing(sqlite3.connect(source)) as source_db:
        extra_columns = {
            row[1] for row in source_db.execute("pragma table_info(extra)")
        }
        needed = {"gene", "rho_avg", "pred.perf.pval"}
        if missing := needed.difference(extra_columns):
            raise ValueError(
                f"missing model-performance columns: {', '.join(sorted(missing))}"
            )
        tables = {
            name: table_sql(source_db, name)
            for name in ("extra", "construction", "sample_info", "weights")
        }
        total_models, p_significant, rho_positive, retained_models = source_db.execute(
            "select count(*), "
            'sum("pred.perf.pval" < ?), '
            "sum(rho_avg > ?), "
            'sum("pred.perf.pval" < ? and rho_avg > ?) '
            "from extra",
            (P_THRESHOLD, RHO_THRESHOLD, P_THRESHOLD, RHO_THRESHOLD),
        ).fetchone()

        with closing(sqlite3.connect(destination)) as output_db:
            for sql in tables.values():
                output_db.execute(sql)
            output_db.execute("attach database ? as source_db", (str(source),))
            output_db.execute(
                "insert into construction select * from source_db.construction"
            )
            output_db.execute(
                "insert into sample_info select * from source_db.sample_info"
            )
            output_db.execute(
                "insert into extra select * from source_db.extra "
                'where "pred.perf.pval" < ? and rho_avg > ?',
                (P_THRESHOLD, RHO_THRESHOLD),
            )
            output_db.execute(
                "insert into weights "
                "select w.* from source_db.weights as w "
                "inner join extra as e on w.gene = e.gene"
            )
            weight_columns = {
                row[1] for row in output_db.execute("pragma table_info(weights)")
            }
            for column, index in (("rsid", "weights_rsid"), ("gene", "weights_gene")):
                if column in weight_columns:
                    output_db.execute(
                        f"create index {quote(index)} on weights ({quote(column)})"
                    )
            if {"rsid", "gene"}.issubset(weight_columns):
                output_db.execute(
                    "create index weights_rsid_gene on weights (rsid, gene)"
                )
            output_db.execute("create index gene_model_summary on extra (gene)")
            retained_weight_rows = output_db.execute(
                "select count(*) from weights"
            ).fetchone()[0]
            output_db.commit()
            output_db.execute("detach database source_db")

    return {
        "input_db": str(source),
        "output_db": str(destination.resolve()),
        "p_threshold": P_THRESHOLD,
        "rho_threshold": RHO_THRESHOLD,
        "total_models": int(total_models),
        "p_lt_0_05": int(p_significant or 0),
        "rho_gt_0_1": int(rho_positive or 0),
        "retained_models": int(retained_models or 0),
        "retained_weight_rows": int(retained_weight_rows),
    }

def discover_models(input_root: Path, tissue: str):
    root = input_root / tissue / "predictdb"
    for source in sorted(root.glob("*/*.db")):
        if source.stem.endswith("_filtered"):
            continue
        yield source.parent.name, source

def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-root", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--tissues", nargs="+", default=["liver", "muscle"])
    args = parser.parse_args()

    output_root = args.output_root.resolve()
    records = []
    for tissue in args.tissues:
        for qtl_type, source in discover_models(args.input_root, tissue):
            destination = output_root / tissue / qtl_type / f"{source.stem}_filtered.db"
            record = filter_model(source, destination)
            record.update({"tissue": tissue, "qtl_type": qtl_type})
            records.append(record)
            log_path = output_root / "logs" / f"{tissue}_{qtl_type}.filter.json"
            log_path.parent.mkdir(parents=True, exist_ok=True)
            log_path.write_text(json.dumps(record, indent=2) + "\n")
            print(
                f"{tissue}\t{qtl_type}\t{record['retained_models']}/{record['total_models']}",
                flush=True,
            )

    manifest = output_root / "filter_manifest.tsv"
    with manifest.open("x", newline="") as handle:
        fields = [
            "tissue",
            "qtl_type",
            "input_db",
            "output_db",
            "p_threshold",
            "rho_threshold",
            "total_models",
            "p_lt_0_05",
            "rho_gt_0_1",
            "retained_models",
            "retained_weight_rows",
        ]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(records)
    (output_root / "filter_rule.json").write_text(
        json.dumps(
            {
                "created_at_utc": datetime.now(timezone.utc).isoformat(),
                "rule": "retain if pred.perf.pval < 0.05 and rho_avg > 0.1",
                "source_equivalence": "GTEx make_filter_dbs.R: zscore_pval < 0.05 and rho_avg > 0.1",
                "models_processed": len(records),
            },
            indent=2,
        )
        + "\n"
    )

if __name__ == "__main__":
    main()
