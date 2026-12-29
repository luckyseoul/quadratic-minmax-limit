"""Checks of new incidence identities. No optimizer or family search."""
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial

import numpy as np
import pytest


def data(q, n, seed):
    rng = np.random.default_rng(seed)
    size = n*q*q
    u = np.zeros((size, size), dtype=np.int64)
    l = np.zeros_like(u)
    sites = list(product(range(n), range(q)))
    connecting = {}
    for i, v in enumerate(sites):
        u[i*q:(i+1)*q, i*q:(i+1)*q] = rng.choice([-1, 1], (q, q))
    for a, b in product(range(q), repeat=2):
        visit = [(i, (b+i*a) % q if i < q else a) for i in range(n)]
        for v, w in combinations(visit, 2):
            j, k = sites.index(v)*q+a, sites.index(w)*q+a
            # In the last fiber of a complete design the site labels
            # already determine a. Index its rows by b.
            if w[0] == q:
                k = sites.index(w)*q+b
            l[j, k] = l[k, j] = rng.choice([-1, 1])
            connecting[v, w], connecting[w, v] = (j, k), (k, j)
    return u, l, sites, connecting


def words(u, l, q):
    p = u.T @ u
    h = u.T @ l @ u
    k = u.T @ l @ l @ u
    r = u @ u.T - q*np.eye(len(l), dtype=np.int64)
    z = u.T @ l @ r @ l @ u
    return p, h, k, r, z


@pytest.mark.parametrize("q,n", [(2, 3), (3, 3), (3, 4), (5, 5), (5, 6)])
@pytest.mark.parametrize("seed", [5, 261])
def test_distinct_line_identity(q, n, seed):
    u, l, _, _ = data(q, n, seed)
    p, h, k, r, z = words(u, l, q)
    # No square roots are taken. H, K and Z are multiplied by
    # q sqrt(n), q n and q^2 n respectively.
    assert np.array_equal(h @ h, q*k+z)
    assert np.array_equal(h @ z, u.T @ (q*l@l@r@l + l@r@l@r@l) @ u)
    assert np.array_equal(k @ z, u.T @ (q*l@l@l@r@l + l@l@r@l@r@l) @ u)
    assert np.array_equal(z @ z, u.T @ (q*l@r@l@l@r@l + l@r@l@r@l@r@l) @ u)
    assert not np.diag(r).any()
    assert not np.diag(h @ p).any()
    assert not np.diag(z @ p).any()
    for i in range(n*q):
        block = slice(i*q, i*q+q)
        assert not z[block, block].any()
    f = np.arange(len(l)) // (q*q)
    same = f[:, None] == f
    assert not h[same].any()
    assert not (h @ p)[same].any()
    assert np.all(np.abs(h[~same]) == 1)
    assert np.array_equal(k[same], (n-1)*p[same])


@pytest.mark.parametrize("q,n", [(2, 3), (3, 2)])
@pytest.mark.parametrize("seed", [5, 73, 151])
def test_exact_conditional_row_sign_average(q, n, seed):
    u, l, _, _ = data(q, n, seed)
    size = len(l)
    _, _, _, r, _ = words(u, l, q)
    # Simultaneous change of all signs on any one line fixes H,K,Z.
    # Each incidence in the first fiber is on a different line.
    total = np.zeros((3, size), dtype=np.int64)
    for flips in product([-1, 1], repeat=size-q*q):
        omega = np.array([1]*(q*q)+list(flips))
        p, h, k, _, z = words(omega[:, None]*u, l, q)
        total += np.array([np.diag(h@z), np.diag(k@z), np.diag(z@z)])
        assert np.trace(h@h@(q*n*p+z)) == (
            q*q*n*(n-1)*np.trace(p@p)+q*np.trace(k@z)+np.trace(z@z))
    assert not total[:2].any()
    diagonal_return = q*(n-1)*np.diag(u.T @ l @ np.diag(np.diag(r@r)) @ l @ u)
    assert np.array_equal(total[2], (1 << (size-q*q))*diagonal_return)


@pytest.mark.parametrize("q,n", [(3, 4), (5, 4), (5, 6)])
@pytest.mark.parametrize("length", [3, 4])
def test_sign_product_multiplicity(q, n, length):
    _, _, sites, link = data(q, n, seed=1)
    start = sites[0]
    counts = {}
    for middle in product(sites, repeat=length-1):
        path = (start, *middle, start)
        steps = list(zip(path, path[1:]))
        if not all(pair in link for pair in steps):
            continue
        row_pairs = [link[pair] for pair in steps]
        if any(left[1] == right[0] for left, right in zip(row_pairs, row_pairs[1:])):
            continue
        assert len(set(path)) == length
        key = 0
        for i, j in row_pairs:
            key ^= (1 << i) ^ (1 << j)
        assert key != 0
        counts[key] = counts.get(key, 0) + 1
    assert counts and max(counts.values()) <= factorial(length-1)


@pytest.mark.parametrize("q,n", [(3, 4), (5, 5), (7, 6), (7, 8)])
@pytest.mark.parametrize("seed", [14, 21])
def test_float_covariance_padding_and_worst_completion(q, n, seed):
    u, l, _, _ = data(q, n, seed)
    p, h, k, _, z = words(u, l, q)
    h = h / (q*np.sqrt(n))
    z = z / (n*q*q)
    p = p / q
    k = k / (n*q)
    j = p+z
    size = n*q*q
    f = np.arange(size) // (q*q)
    same = f[:, None] == f
    theta, t = (n-1)/n, np.sqrt(3)
    d = 2+theta**2+t*t*theta
    assert np.isclose(np.trace(h@h@j),
                      theta*np.trace(p@p)+np.trace(k@z)+np.trace(z@z))
    pair = np.zeros_like(j)
    for s in [-1, 1]:
        y = (j+s*t*h)@(j+s*t*h)
        scale = 1/np.sqrt(np.maximum(np.diag(y), d))
        corr = scale[:, None]*y*scale[None, :]
        assert np.max(np.diag(corr)) <= 1+1e-12
        np.fill_diagonal(corr, 1)
        assert np.linalg.eigvalsh(corr)[0] >= -1e-11
        pair += s*(2/np.pi)*np.arcsin(np.clip(corr, -1, 1))/2
    # Fill every remaining edge against the actual paired law.
    fill = np.where(same, -np.where(pair >= 0, 1, -1), 0)/np.sqrt(size)
    np.fill_diagonal(fill, 0)
    assert np.isclose(np.sum(fill*pair), -np.abs(pair[same]).sum()/np.sqrt(size))
    assert np.linalg.norm(fill) <= np.sqrt(size/n)+1e-10
    assert abs(np.trace(fill@h@j)) <= np.sqrt(size/n)*np.linalg.norm((h@z)[same])+1e-10
    leading = (2*t/(np.pi*d))*np.trace((h+fill)@h@j)
    both = sum(s*np.trace((h+fill)@(j+s*t*h)@(j+s*t*h)) for s in [-1, 1])
    assert np.isclose(both/(2*np.pi*d), leading)


def test_gap_decimal():
    assert 3 > (F(551, 1000)*F(22, 7))**2
