"""Input provenance, software version, and completion checks for mapping outputs."""
from importlib import metadata
import json
from pathlib import Path
import sys

def prepare_output(output_root, tissue, *, implementation=None):
    output = Path(output_root) / "mapping"
    if implementation is not None:
        output = output / implementation
    folder = output / tissue
    folder.mkdir(parents=True, exist_ok=True)
    return output, folder

def capture_context(inputs, parameters, *, code_files=None):
    versions = {
        name: metadata.version(name)
        for name in ["tensorqtl", "torch", "numpy", "pandas", "scipy", "pandas-plink"]
    }
    if versions["tensorqtl"] != "1.0.10":
        raise RuntimeError("This mapping implementation requires tensorqtl==1.0.10")

    def identity(path):
        path = Path(path).resolve(strict=True)
        if not path.is_file():
            raise ValueError(f"Expected an input file: {path}")
        stat = path.stat()
        return dict(
            path=str(path),
            size=stat.st_size,
            mtime_ns=stat.st_mtime_ns,
            device=stat.st_dev,
            inode=stat.st_ino,
        )

    source = Path(__file__).resolve().parent
    return {
        "inputs": {name: identity(path) for name, path in sorted(inputs.items())},
        "code": {
            name: identity(source / name)
            for name in (
                code_files
                if code_files is not None
                else [
                    "leave_one_layer_out.py",
                    "cached_conditional.py",
                    "mapping_validation.py",
                ]
            )
        },
        "parameters": json.loads(json.dumps(parameters)),
        "software": versions,
        "python": sys.version,
        "interpreter": str(Path(sys.executable).resolve()),
    }

def require_report(
    path, context, *, validation=False, validation_key="native_equivalence_verified"
):
    path = Path(path)
    try:
        report = json.loads(path.read_text(encoding="utf-8"))
    except (FileNotFoundError, json.JSONDecodeError, UnicodeError):
        report = None
    if (
        not isinstance(report, dict)
        or report.get("validation_context") != context
        or (validation and report.get(validation_key) is not True)
    ):
        raise RuntimeError(
            f"Missing, failed or stale mapping report: {path}. "
            "Run validate for this tissue with the current inputs and environment. "
            "Use a new output root when existing outputs are incompatible."
        )
    return report
