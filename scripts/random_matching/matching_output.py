"""Keep generated diagnostics separate from the original research receipts."""

import json
import os
from pathlib import Path
import tempfile


def write_result(name, record):
    """Write a new JSON file and report its location."""
    configured = os.environ.get("QML_MATCHING_OUTPUT_DIR")
    dest = Path(configured) if configured else Path(tempfile.mkdtemp(prefix="qml-matching-"))
    dest.mkdir(parents=True, exist_ok=True)
    path = dest / name
    data = json.dumps(record, indent=1, allow_nan=False) + "\n"
    with path.open("x", encoding="utf-8") as output:
        output.write(data)
    print(f"Wrote {path}")
    return path
