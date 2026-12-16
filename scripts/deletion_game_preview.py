"""Exact value of seeing one round of flips before choosing a deletion.

The old class polynomials, indexed by their original representatives, are
the only game inputs. Rebuild the one-flip graph only for transitions out
of an initial class. This does not repeat optimization over the spin cube.
"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from math import comb
import json
import multiprocessing
from pathlib import Path

import numpy as np

from deletion_game_common import delete, edges, flip
from deletion_game_exact import apply_weights, certificate, shells


def transition(a):
    return [_labels[certificate(flip(a, *e))] for e in edges(len(a))]


def table(folder, n):
    with np.load(folder / f"polynomials_{n}.npz") as src:
        return [tuple(map(int, a)) for a in src["reps"]], src["coeff"], src["delete"]


def scores(cols, q):
    return apply_weights(cols, q.numerator, q.denominator)


def noisy_law(adj, start):
    initial = np.zeros(len(adj), dtype=np.int64)
    initial[start] = 1
    routes = list(shells(initial, adj, transpose=True))
    for j, t in enumerate(routes):
        assert t.sum() == comb(adj.shape[1], j)
    return routes


def split(a, q):
    assert 0 <= a <= q < F(1, 2)
    b = (q-a)/(1-2*a)
    assert a+b-2*a*b == q and 0 <= b <= q
    return b


def optimal_rule(order, full, prev, deleted, routes, q, a):
    b = split(a, q)
    d = comb(order, 2)
    # At the intermediate state, only the continuation is still random.
    prefix = scores(routes, a)
    scale = a.denominator**d
    assert sum(prefix) == scale
    whole = scores(full, b)
    old = scores(prev, b)*b.denominator**(order-1)
    assert all(type(x) is int for x in (prefix[0], whole[0], old[0]))
    r = old[deleted].min(axis=1)
    assert np.all(whole >= r)
    den = scale*b.denominator**d
    score = F(prefix @ whole, den)
    saving = F(prefix @ (whole-r), den)
    # The first state is itself a legal template at residual rate b.
    tail_min = F(min(old), b.denominator**d)
    full_min = F(min(whole), b.denominator**d)
    assert saving <= score-tail_min
    return dict(a=str(a), b=str(b), score=str(score), saving=str(saving),
                conditional_full_min=str(full_min), residual_min=str(tail_min),
                excess_over_increment=str(saving-(full_min-tail_min)))


def level_one(n, idx, a, full, surviving, old_labels, adj, q):
    # Positive price = improvement from reversing a template sign.
    den = q.denominator**comb(n, 2)
    edge = edges(n)
    p = [full[idx]-full[j] for j in adj[idx]]
    assert max(p) <= 0
    groups = []
    for i in range(n):
        b = delete(a, i)
        base = surviving[old_labels[certificate(b)]]
        save = full[idx]-base
        rest = {}
        labels = [j for j in range(n) if j != i]
        for u, v in edges(n-1):
            j = old_labels[certificate(flip(b, u, v))]
            rest[labels[u], labels[v]] = base-surviving[j]
        # Change in expected deletion saving on flipping each template edge.
        diff = [rest.get(e, 0)-x for e, x in zip(edge, p, strict=True)]
        rho = 1-2*q
        weight = q*(1-q)/(rho*den)**2
        retained = sum(x*x for e, x in zip(edge, diff) if i not in e)
        missing = sum(x*x for e, x in zip(edge, diff) if i in e)
        groups.append(dict(vertex=i, saving=str(F(save, den)),
            positive_count=sum(x > 0 for x in rest.values()),
            singles=str(F(sum(max(x, 0) for x in rest.values()), den)),
            best_single=str(F(max(rest.values()), den)),
            surviving_variance=str(weight*retained), row_variance=str(weight*missing)))
    return groups


def run_order(folder, n, workers):
    global _labels
    reps, full, deleted = table(folder, n)
    smaller, prev, _ = table(folder, n-1)
    inputs = json.loads((folder/f"games_{n}.json").read_text())["rates"]
    old_labels = {certificate(a): i for i, a in enumerate(smaller)}
    _labels = {certificate(a): i for i, a in enumerate(reps)}
    assert len(_labels) == len(reps) and len(old_labels) == len(smaller)
    ctx = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(max_workers=min(workers, len(reps)), mp_context=ctx) as pool:
        adj = np.array(list(pool.map(transition, reps, chunksize=12)), dtype=np.int32)
    assert np.array_equal(full[0][adj].sum(axis=1), full[1])
    out, laws = [], {}
    for item in inputs:
        q = F(*item["q"])
        if not 0 < q < F(1, 2):
            continue
        f = scores(full, q)
        s = scores(prev, q)*q.denominator**(n-1)
        den = item["den"]
        assert min(f) == item["min"] and den == q.denominator**comb(n, 2)
        for game in item["games"]:
            idx = game["idx"]
            assert tuple(game["masks"]) == reps[idx] and f[idx] == min(f)
            if idx not in laws:
                laws[idx] = noisy_law(adj, idx)
            groups = level_one(n, idx, reps[idx], f, s, old_labels, adj, q)
            mean = sum(map(F, (g["saving"] for g in groups)))/n
            moment = F(sum(z*z*w for _, _, z, w in game["score_tie_min_saving"]), n*den)
            var = moment-sum(F(g["saving"])**2 for g in groups)/n
            star = sum(F(g["row_variance"]) for g in groups)/n
            old = sum(F(g["surviving_variance"]) for g in groups)/n
            assert 0 <= old+star <= var
            assert mean == F(sum(game["saving"]), n*den)
            # Prefixes include a=q/n and a=q/2 for paired trials.
            rates = sorted({q*r for r in (0, F(1, n), F(1, 4), F(1, 2), F(3, 4), 1)})
            vals = [optimal_rule(n, full, prev, deleted, laws[idx], q, a) for a in rates]
            best = max(game["saving"])
            oracle = sum(z*w for z, w in game["adaptive_saving"])
            assert F(vals[0]["saving"]) == F(best, den)
            assert F(vals[-1]["saving"]) == F(oracle, den)
            assert all(F(r["score"]) == F(f[idx], den) for r in vals)
            assert all(F(y["saving"]) >= F(x["saving"]) for x, y in zip(vals, vals[1:]))
            out.append(dict(n=n, q=str(q), idx=idx, points=vals, vertices=groups,
                target=str(F(3*f[idx], 2*n*den)), variance=str(var),
                star=str(star), retained=str(old), remainder=str(var-star-old)))
    print("n", n, "inputs", len(out), "states", len(reps), flush=True)
    return out


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--workers", type=int, default=32)
    args = parser.parse_args()
    games = [r for n in range(5, 11) for r in run_order(args.folder, n, args.workers)]
    with args.out.open("x") as f:
        f.write(json.dumps(games, sort_keys=True, indent=2)+"\n")
