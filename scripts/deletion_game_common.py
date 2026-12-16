"""Paired before/after deletion game, shared integer utilities.

An order-n signing is a tuple of n bit masks. Bit j in row i is set
when A_ij = -1. The last spin is positive when enumerating responses.
"""

from functools import cache
from itertools import combinations
from math import comb

import numpy as np


@cache
def edges(n):
    return tuple(combinations(range(n), 2))


def flip(a, i, j):
    b = list(a)
    b[i] ^= 1 << j
    b[j] ^= 1 << i
    return tuple(b)


def delete(a, i):
    lo = (1 << i) - 1
    return tuple((v & lo) | ((v >> (i + 1)) << i)
                 for j, v in enumerate(a) if j != i)


def as_masks(matrix):
    return tuple(sum(1 << j for j, v in enumerate(row) if v < 0)
                 for row in matrix)


def as_matrix(a):
    n = len(a)
    b = 1 - 2 * ((np.asarray(a, dtype=np.int64)[:, None] >> np.arange(n)) & 1)
    assert np.all(b == b.T) and np.all(b.diagonal() == 1)
    np.fill_diagonal(b, 0)
    return b


def c4_by_vertex(a):
    """Signed sum of unoriented simple four-cycles through each vertex."""
    n = len(a)
    b = as_matrix(a)
    return (((b @ b) ** 2).sum(axis=1) - (n - 1) * (2 * n - 3)) // 2


@cache
def spins(n):
    return (1 - 2 * ((np.arange(1 << (n - 1))[:, None] >> np.arange(n)) & 1)
            ).astype(np.int16)


def respond(a):
    """Max, number of winning pairs {x,-x}, least field and actual saving."""
    x = spins(len(a))
    w = (x @ as_matrix(a).astype(np.int16)) * x
    q = w.sum(axis=1, dtype=np.int32) // 2
    m = int(abs(q).max())
    win = abs(q) == m
    field = (w[win] * np.sign(q[win, None])).min(axis=0)
    saved = m - abs(q[:, None] - w).max(axis=0)
    assert np.all((saved >= 0) & (saved <= field))
    return m, int(win.sum()), tuple(map(int, field)), tuple(map(int, saved))


def predictor_costs(a, num, den, raw, one_sum):
    """Smaller is better, ties resolved uniformly among clean labels.

    raw[i] is the old maximum on deleting i. one_sum[i] is the
    sum of the maxima of that restriction after each single flip.
    """
    assert 0 <= 2 * num <= den and den > 0
    assert len(a) == len(raw) == len(one_sum)
    return {
        "clean": list(map(int, raw)),
        "one": [(den - num) * int(v) + num * int(s)
                for v, s in zip(raw, one_sum, strict=True)],
        "cycles": list(map(int, -c4_by_vertex(a))),
    }


def one_flip_sums(a):
    """Single-edge neighbors of every restriction, using just two gap levels.

    For any maximizing spin orientation y, a single reversal costs +2
    if the edge is opposed by some winner. Otherwise it costs 0 if
    some deficit-two spin opposes it and -2 on all remaining edges.
    """
    n = len(a)
    x = spins(n)
    w = (x @ as_matrix(a).astype(np.int16)) * x
    q = w.sum(axis=1, dtype=np.int32) // 2
    raw, one = [], []
    for i in range(n):
        value = q - w[:, i]
        base = int(abs(value).max())
        assert base > 2
        indices = np.flatnonzero(abs(value) >= base - 2)
        opp0, opp2 = 0, 0
        neg = [(j, k, 1 - 2 * ((a[j] >> k) & 1))
               for j, k in edges(n) if i not in (j, k)]
        for r in indices:
            s = 1 if value[r] > 0 else -1
            mask = sum(1 << bit for bit, (j, k, b) in enumerate(neg)
                       if s * b * int(x[r, j]) * int(x[r, k]) < 0)
            if abs(value[r]) == base:
                opp0 |= mask
            else:
                opp2 |= mask
        raw.append(base)
        one.append(comb(n - 1, 2) * (base - 2) + 4 * opp0.bit_count()
                   + 2 * (opp2 & ~opp0).bit_count())
    return raw, one
