"""Checks for evidence/NOTE_2026-11-15_RANDOM_MATCHING_CRYSTALS.md."""
import json
import os
import sys
from fractions import Fraction
from math import comb

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "scripts", "random_matching"))

from rm_lib import (chain_flat, exact_by_enumeration, flat_type, full_tables,  # noqa: E402
                    half_flat_type, one_level_defect, quad, quad_form_identity_holds, sylvester, cube)

EVID = os.path.join(ROOT, "evidence", "random_matching_20261115")
NOTE = os.path.join(ROOT, "evidence", "NOTE_2026-11-15_RANDOM_MATCHING_CRYSTALS.md")


@pytest.fixture(scope="module")
def tables():
    return full_tables(32)


def test_totals_are_two_to_the_n(tables):
    for N, X in tables.items():
        assert sum(X.values()) == 2 ** N


@pytest.mark.parametrize("N", [4, 8])
def test_recursion_equals_exhaustive_enumeration(tables, N):
    assert exact_by_enumeration(N) == tables[N]


def test_exact_values(tables):
    assert tables[4][flat_type(4)] == 8
    assert tables[16][flat_type(16)] == Fraction(896, 5)
    assert tables[8][half_flat_type(8)] == 112
    x32 = tables[32][half_flat_type(32)]
    assert x32 == Fraction(9175400192, 89375)
    ch = chain_flat(4, base=tables)
    x128 = ch[128][half_flat_type(128)]
    x256 = ch[256][flat_type(256)]
    assert ch[256][flat_type(256)] == x128 ** 2 / comb(128, 64)
    assert chain_flat(3, base=tables)[64][flat_type(64)] == x32 ** 2 / comb(32, 16)
    assert 1.380e-19 < float(x256) < 1.381e-19          # Corollary 2
    rec = json.load(open(os.path.join(EVID, "exact_counts.json")))
    assert rec["expected_crystals"]["256"]["exact"] == f"{x256.numerator}/{x256.denominator}"
    assert rec["expected_half_flat"]["128"]["exact"] == f"{x128.numerator}/{x128.denominator}"


def test_sylvester_member_has_bent_crystals():
    # P = I at every level gives Sylvester; its crystals at order 16 are the 896 bent functions of 4 variables.
    H = sylvester(4)
    V = np.abs(cube(16) @ H.T)
    assert int((V == 4).all(axis=1).sum()) == 896


@pytest.mark.parametrize("q", [1, 2, 3])
def test_quadrupling_identity(q):
    rng = np.random.default_rng(q)
    for _ in range(3):
        A = np.triu(rng.choice([-1, 1], size=(q, q))); A = A + np.triu(A, 1).T
        D = np.triu(rng.choice([-1, 1], size=(q, q))); D = D + np.triu(D, 1).T
        B = rng.choice([-1, 1], size=(q, q))
        assert quad_form_identity_holds(A, D, B)


@pytest.mark.parametrize("k", [1, 2])
def test_flatness_and_inheritance(k):
    rng = np.random.default_rng(7 + k)
    A = sylvester(2 * k); D = -A; q = A.shape[0]
    X = cube(q)
    pA = X[np.argmax(np.einsum("ij,jk,ik->i", X, A, X))]
    sD = X[np.argmax(np.einsum("ij,jk,ik->i", X, D, X))]
    assert pA @ A @ pA == q * int(round(q ** 0.5)) and sD @ D @ sD == q * int(round(q ** 0.5))
    for _ in range(3):
        B = sylvester(2 * k)[rng.permutation(q)][:, rng.permutation(q)]
        M = quad(A, D, B)
        assert np.array_equal(M @ M, 4 * q * np.eye(4 * q, dtype=np.int64))
        x = np.concatenate([pA, pA, sD, -sD])
        assert x @ M @ x == 8 * q * int(round(q ** 0.5))     # = lambda_max(M) |x|^2


def test_one_level_identity():
    rng = np.random.default_rng(3)
    for N in (8, 64, 500):
        a = np.abs(rng.normal(size=N)); b = np.abs(rng.normal(size=N))
        a *= np.sqrt(N / (a ** 2).sum()); b *= np.sqrt(N / (b ** 2).sum())
        lhs, rhs = one_level_defect(a, b)
        assert abs(lhs - rhs) < 1e-8 * N


def test_receipts():
    mc = json.load(open(os.path.join(EVID, "monte_carlo.json")))
    for row in mc["order16"]["rows"]:
        assert abs(row["monte_carlo_mean"] - row["exact"]) <= 0.05 * row["exact"] + 1
    o32 = mc["order32_half_flat"]
    assert abs(o32["mean"] - o32["exact"]) < 3 * o32["standard_error"]
    sym = json.load(open(os.path.join(EVID, "symmetric_checks.json")))
    assert sym["quadrupling_identity_random_blocks"]["all_hold"]
    assert all(r["M2_equals_4qI"] and r["lifted_is_crystal"] for r in sym["inheritance"])
    big = [r for r in sym["naive_symmetric_recursion_spectrum"]["rows"] if r["n"] >= 512]
    assert all(r["lambda_max/sqrt(n-1)"] > 1.6 and abs(r["fourth_moment"] - 5 / 3) < 0.02 for r in big)


def test_note_states_status_and_numbers():
    text = open(NOTE).read()
    assert "still OPEN" in text and "src/original_mo_status.py" in text
    for s in ("896/5", "9175400192/89375", "1.3802555", "17.534176", "5/3"):
        assert s in text
