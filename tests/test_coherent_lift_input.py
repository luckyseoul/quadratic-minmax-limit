"""Host input regressions; no large cube or GPU run is performed."""
from itertools import product
import importlib.util
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("lift_sign_equivalence",
    ROOT / "scripts/coherent_lift_sign_equivalence.py")
equivalence = importlib.util.module_from_spec(spec)
spec.loader.exec_module(equivalence)


@pytest.fixture(scope="module")
def host_driver(tmp_path_factory):
    compiler = shutil.which("g++")
    if not compiler:
        pytest.skip("host C++ compiler unavailable")
    folder = tmp_path_factory.mktemp("lift_input")
    source = folder / "driver.cpp"
    source.write_text('''#include <iostream>
#include "coherent_lift_input.hpp"
int main(int argc,char**argv) {
  try {
    int m; std::cin >> m;
    std::vector<float> b(m*m); for(auto &v:b) std::cin >> v;
    int d=argc>1?qml::lift_sign(argv[1]):1;
    auto cross=qml::lift_cross_block(b,m,d);
    for(float v:cross) std::cout << v << " ";
    return 0;
  } catch(const std::exception &e) { std::cerr<<e.what(); return 2; }
}''')
    exe = folder / "driver"
    subprocess.run([compiler, "-std=c++17", "-Wall", "-Wextra", "-Werror",
                    "-I", str(ROOT / "scripts"), str(source), "-o", str(exe)], check=True)
    return exe


def run_driver(exe, B, sign=None):
    data = str(len(B)) + "\n" + "\n".join(" ".join(map(str, r)) for r in B)
    return subprocess.run([str(exe)] + ([] if sign is None else [str(sign)]),
                          input=data, text=True, capture_output=True)


def phi(B):
    return max(abs(sum(B[i][j]*x[i]*x[j] for i in range(len(B)) for j in range(i)))
               for x in product((-1, 1), repeat=len(B)))


def test_host_cross_blocks_match_two_lift_definitions(host_driver):
    B = [[0, 1, -1], [1, 0, 1], [-1, 1, 0]]
    for sign in (-1, 1):
        proc = run_driver(host_driver, B, sign)
        assert proc.returncode == 0
        values = list(map(float, proc.stdout.split()))
        cross = [[int(values[i+j*3]) for j in range(3)] for i in range(3)]
        assert cross == [[B[i][j] + (sign if i == j else 0) for j in range(3)] for i in range(3)]
        K = [B[i] + cross[i] for i in range(3)] + [cross[i] + [-v for v in B[i]] for i in range(3)]
        assert phi(K) == max(abs(sum(B[i][j]*(x[i]*x[j]-y[i]*y[j])
                                  for i in range(3) for j in range(i))
                                + sum(cross[i][j]*x[i]*y[j] for i in range(3) for j in range(3)))
                             for x in product((-1, 1), repeat=3) for y in product((-1, 1), repeat=3))
    assert run_driver(host_driver, B).stdout == run_driver(host_driver, B, 1).stdout


@pytest.mark.parametrize("sign", [0, 2, -2, "1garbage"])
def test_invalid_sign_is_rejected(host_driver, sign):
    assert run_driver(host_driver, [[0, 1, -1], [1, 0, 1], [-1, 1, 0]], sign).returncode == 2


def test_invalid_matrix_is_rejected(host_driver):
    assert run_driver(host_driver, [[0, 1, -1], [-1, 0, 1], [-1, 1, 0]]).returncode == 2


def test_sign_equivalence_certificate_is_checked_exactly():
    path = ROOT / "evidence/coherent_BI_lift_20260919/B25.txt"
    receipt = ROOT / "evidence/branch_integration_20261113/b25_sign_equivalence.json"
    B = equivalence.read_matrix(path)
    record = json.loads(receipt.read_text())
    assert record["matrix_sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
    assert hashlib.md5(path.read_bytes()).hexdigest() == "4877cb1cb3ed29b09e91d1dcab1372fd"
    assert equivalence.verify(B, record["permutation"], record["signs"])
    bad = record["signs"].copy()
    bad[0] *= -1
    assert not equivalence.verify(B, record["permutation"], bad)
