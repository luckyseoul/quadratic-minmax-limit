"""Fresh output directories for finite scratch runs; retained results are read-only."""

from __future__ import annotations

import json
from pathlib import Path
import tempfile


ROOT = Path(__file__).resolve().parents[1]


def new_run_directory(output_dir=None, *, label="scratch") -> Path:
    if output_dir is not None:
        path = Path(output_dir)
        path.mkdir(parents=True, exist_ok=False)
        return path
    runs = ROOT / "runs"
    runs.mkdir(exist_ok=True)
    return Path(tempfile.mkdtemp(prefix=f"{label}-", dir=runs))


def write_new_json(path: Path, value) -> None:
    with path.open("x", encoding="utf-8") as handle:
        json.dump(value, handle, indent=2)
        handle.write("\n")
