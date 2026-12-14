"""Software checks for the November diagnostics. No searches or sampling runs."""

import importlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest


SCRIPTS = Path(__file__).resolve().parents[1] / "scripts" / "random_matching"


def test_diagnostics_are_idle_on_import(tmp_path, monkeypatch):
    monkeypatch.setenv("QML_MATCHING_OUTPUT_DIR", str(tmp_path))
    program = """
import rm_lib
def unexpected(*args, **kwargs):
    raise AssertionError("diagnostic started on import")
rm_lib.cube = rm_lib.sample = rm_lib.full_tables = rm_lib.quad_form_identity_holds = unexpected
import crystals, mc_check, naive_recursion, symmetric_checks
assert mc_check.cube16.cache_info().currsize == 0
"""
    result = subprocess.run([sys.executable, "-B", "-c", program], cwd=SCRIPTS,
                            capture_output=True, text=True, timeout=10)
    assert result.returncode == 0, result.stderr
    assert result.stdout == ""
    assert not list(tmp_path.iterdir())


def test_output_is_exclusive_and_defaults_to_fresh_directories(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    output = importlib.import_module("matching_output")
    monkeypatch.setattr(output.tempfile, "tempdir", str(tmp_path))
    monkeypatch.delenv("QML_MATCHING_OUTPUT_DIR", raising=False)
    first = output.write_result("sample.json", {"fixture": 1})
    second = output.write_result("sample.json", {"fixture": 2})
    assert first.parent != second.parent
    assert first.parent.parent == second.parent.parent == tmp_path
    monkeypatch.setenv("QML_MATCHING_OUTPUT_DIR", str(first.parent))
    with pytest.raises(FileExistsError):
        output.write_result("sample.json", {"fixture": 3})
    assert json.loads(first.read_text()) == {"fixture": 1}
    assert json.loads(second.read_text()) == {"fixture": 2}


def test_sample_scores_are_replayable_and_malformed_states_rejected(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    naive = importlib.import_module("naive_recursion")
    matrix = np.array([[0, -1, 1], [-1, 0, 1], [1, 1, 0]])

    def response(text):
        return lambda *a, **kw: subprocess.CompletedProcess(a, 0, stdout=text)

    monkeypatch.setattr(naive.subprocess, "run", response("1 1 1 1\n3 1 1 -1\n"))
    row = naive.sample_record(matrix, "fixture", 1)
    assert row["upper_triangle"] == "-++" and row["witness_x"] == "++-"
    assert row["Phi_lower"] == 3
    for bad in ("", "1 1 1 1\n", "1 1 1 1\n3 1 1 0", "1 1 1 1\n-3 1 1 -1"):
        monkeypatch.setattr(naive.subprocess, "run", response(bad))
        with pytest.raises(ValueError):
            naive.sample_record(matrix, "fixture", 1)
