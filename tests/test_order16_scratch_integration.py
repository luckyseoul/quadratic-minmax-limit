"""Small implementation regressions; no order-16 search or old campaign replay."""

from dataclasses import asdict
from itertools import product
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pytest


SCRATCH = Path(__file__).resolve().parents[1] / "evidence" / "seidel-quadratic-limit-scratch-2026-11-04"
sys.path.insert(0, str(SCRATCH))
from experiment.constructive import _score_from_matrix, local_search_candidate, maximize_abs_score
from experiment.exact import exact_f
from experiment.output import new_run_directory, write_new_json
from experiment.sylvester_and_hunt import phi_matrix


def test_integral_scores_promote_before_numpy_matrix_products():
    # 2Q=156 exceeds signed int8; the analytic maximum is attained at all ones.
    a = np.ones((13, 13), dtype=np.int8) - np.eye(13, dtype=np.int8)
    assert _score_from_matrix(a, np.ones(13, dtype=np.int8)) == 78
    assert phi_matrix(a) == 78


def test_candidate_is_retained_and_score_is_not_reported_as_a_bound_on_minimum():
    result = local_search_candidate(4, seed=31, n_outer=0, n_restarts=1)
    a = result.candidate_matrix
    exact_candidate_norm = max(abs(sum(a[i][j]*x[i]*x[j] for i in range(4) for j in range(i)))
                               for x in product((-1, 1), repeat=4))
    assert 0 <= result.estimated_phi <= exact_candidate_norm
    assert "no bound on m_n" in result.scope
    assert "upper_f" not in asdict(result)
    assert all(a[i][i] == 0 for i in range(4))
    assert all(a[i][j] == a[j][i] and a[i][j] in (-1, 1)
               for i in range(4) for j in range(i))


def test_invalid_input_and_exhaustive_budgets_are_rejected():
    with pytest.raises(ValueError):
        maximize_abs_score(np.array([[0, 1.5], [1.5, 0]]), np.random.default_rng(1))
    with pytest.raises(ValueError, match="budget"):
        phi_matrix(np.ones((4, 4), dtype=int)-np.eye(4, dtype=int), max_states=1)
    with pytest.raises(ValueError, match="1..7"):
        exact_f(10)


def test_output_creation_is_exclusive_and_preserves_previous_bytes(tmp_path):
    folder = new_run_directory(tmp_path / "new")
    path = folder / "result.json"
    write_new_json(path, {"scope": "fixture"})
    before = path.read_bytes()
    with pytest.raises(FileExistsError):
        write_new_json(path, {"scope": "replacement"})
    with pytest.raises(FileExistsError):
        new_run_directory(folder)
    assert path.read_bytes() == before


def test_finite_python_runner_uses_a_distinct_schema_and_refuses_replay(tmp_path):
    output = tmp_path / "run"
    command = [sys.executable, "-B", "-m", "experiment.run_experiment1", "--max-exact", "0",
               "--skip-constructive", "--output-dir", str(output)]
    subprocess.run(command, cwd=SCRATCH, check=True, capture_output=True, text=True, timeout=15)
    path = output / "experiment1-python.json"
    before = path.read_bytes()
    record = json.loads(before)
    assert record["schema"] == "finite_heuristic_diagnostic_v2"
    assert record["candidate_estimates"] == []
    assert record["exact_verification"] == {}
    assert record["claims"]["half_is_finite_upper_bound"] is False
    assert record["claims"]["candidate_norms_certified"] is False
    second = subprocess.run(command, cwd=SCRATCH, capture_output=True, timeout=15)
    assert second.returncode != 0
    assert path.read_bytes() == before


@pytest.mark.parametrize("name", ["hunt_f16_28", "sylvester_and_hunt", "compute_B2_ladder",
                                  "amplification_eta", "verify_knife_edge"])
def test_importing_hunt_and_diagnostic_modules_does_not_start_work(name):
    result = subprocess.run([sys.executable, "-B", "-c", f"import experiment.{name}"],
                            cwd=SCRATCH, capture_output=True, text=True, timeout=15)
    assert result.returncode == 0, result.stderr
    assert result.stdout == ""


def test_powershell_sources_parse_and_output_helper_preserves_files(tmp_path):
    pwsh = shutil.which("pwsh")
    if not pwsh:
        pytest.skip("PowerShell runtime unavailable; no PowerShell execution claimed")
    # File parsing and output guards only; no experimental runner is invoked.
    quote = lambda p: "'" + str(p).replace("'", "''") + "'"
    code = "$ErrorActionPreference='Stop'; "
    code += f"Get-ChildItem -LiteralPath {quote(SCRATCH/'experiment')} -Filter '*.ps1' | ForEach-Object {{ "
    code += "$tokens=$null; $errors=$null; [System.Management.Automation.Language.Parser]::ParseFile($_.FullName,[ref]$tokens,[ref]$errors) | Out-Null; if($errors.Count){throw ($errors | Out-String)} }; "
    code += f". {quote(SCRATCH/'experiment'/'Output.ps1')}; "
    code += f"$dir=New-ExperimentRunDirectory -Root {quote(tmp_path)} -Label fixture -OutputDir {quote(tmp_path/'new')}; "
    code += "$file=Join-Path $dir result.txt; Write-NewTextFile -Path $file -Text original; "
    code += "$blocked=$false; try { Write-NewTextFile -Path $file -Text replacement } catch { $blocked=$true }; "
    code += "if(-not $blocked -or (Get-Content -Raw $file).Trim() -ne 'original'){throw 'overwrite guard failed'}"
    code += f"; . {quote(SCRATCH/'experiment'/'Exact.ps1')}; "
    code += "$rejected=$false; try { Get-ExactF -N 10 | Out-Null } catch { $rejected=$true }; "
    code += "if(-not $rejected){throw 'unsupported exhaustive order was not rejected'}"
    subprocess.run([pwsh, "-NoProfile", "-Command", code], check=True, capture_output=True,
                   text=True, timeout=30)


def test_legacy_csharp_tools_compile_and_help_does_not_launch_a_hunt(tmp_path):
    compiler, runtime = shutil.which("mcs"), shutil.which("mono")
    if not compiler or not runtime:
        pytest.skip("Mono compiler/runtime unavailable; no C# execution claimed")
    for name in ("Order16Hunt", "Block8Hunt"):
        exe = tmp_path / (name + ".exe")
        subprocess.run([compiler, "-out:"+str(exe), str(SCRATCH/(name+".cs"))],
                       check=True, capture_output=True, text=True, timeout=30)
        help_result = subprocess.run([runtime, str(exe), "--help"], check=True,
                                     capture_output=True, text=True, timeout=10)
        assert "Usage:" in help_result.stdout
        assert "[BEST]" not in help_result.stdout
        if name == "Order16Hunt":
            # Exercise the pretty-printed witness parser and exact scorer, then
            # stop on its intentional non-30 seed check before any search.
            witness = tmp_path / "fixture.json"
            witness.write_text(json.dumps({"A": [[int(i != j) for j in range(16)]
                                                  for i in range(16)]}, indent=2))
            record = subprocess.run([runtime, str(exe), str(witness), "0", "1",
                                     str(tmp_path/"rejected-seed")], capture_output=True,
                                    text=True, timeout=15)
            assert record.returncode == 2
            assert "Witness Phi=120 MISMATCH" in record.stdout
            assert "Multi-start" not in record.stdout
