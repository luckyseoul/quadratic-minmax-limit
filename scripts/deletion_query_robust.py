"""One-bit deletion rules, adaptive inspection, and margins on a noise interval.

Transport the vector of all ten survivor costs along checked signed symmetries.
Use one representative per orbit of inspection sets, and one representative
per orbit of allowed pairs of deletions. Scores are Hamming shell sums.
"""

from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import combinations
import json
from math import comb
import multiprocessing
from pathlib import Path

import numpy as np

from deletion_game_common import as_matrix, delete
from deletion_game_exact import certificate
from deletion_game_interval import transform
import deletion_query_interval as d
from deletion_game_queries import child

PANEL = (31, 33, 512)
E = d.E


def symmetries(full):
    """Extend partial permutations, fixing the switch at vertex zero."""
    a = as_matrix(full).tolist()

    def visit(p, switch, orientation):
        u = len(p)
        if u == 10:
            assert all(a[p[i]][p[j]] == orientation * switch[i] * switch[j] * a[i][j]
                       for i, j in E)
            yield p
            return
        for v in range(10):
            if v in p:
                continue
            s = orientation * a[p[0]][v] * a[0][u]
            if all(a[p[i]][v] == orientation * switch[i] * s * a[i][u] for i in range(u)):
                yield from visit(p + (v,), switch + (s,), orientation)

    for v in range(10):
        for orientation in (-1, 1):
            yield from visit((v,), (1,), orientation)


def orbit_maps(group, k):
    edge_maps = {p: [E.index(tuple(sorted((p[i], p[j])))) for i, j in E] for p in group}
    seen = {}
    reps = []
    for ids in combinations(range(45), k):
        if ids in seen:
            continue
        for p, emap in edge_maps.items():
            new = tuple(emap[i] for i in ids)
            sorted_ids = tuple(sorted(new))
            if sorted_ids not in seen:
                # Answer at bit h for the image goes to position new.index(...)
                # at the representative. Vertex p[i] has the old cost of i.
                positions = [new.index(j) for j in sorted_ids]
                answers = [sum(((a >> h) & 1) << j for h, j in enumerate(positions))
                           for a in range(1 << k)]
                seen[sorted_ids] = (len(reps), answers, [p.index(i) for i in range(10)])
        reps.append(ids)
    assert len(seen) == comb(45, k)
    return reps, seen


def shell_table(ids):
    return np.stack([d.masses(ids, i) for i in range(10)], axis=1)


def decide(reps, images, actions, at, depth):
    # Each value is a cost TIMES probability. Force exactly depth inspections,
    # since the answer to a new question can always be ignored.
    values = {}
    how = {}
    for ids, (rep, perm, vs) in images.items():
        raw = reps[rep]
        rows = []
        for a, mask in enumerate(perm):
            cost, i = min((raw[mask][vs[v]], v) for v in actions)
            rows.append(cost)
            how[ids, a] = i
        values[ids] = rows
    best_fixed, support = min((sum(row), ids) for ids, row in values.items())
    fixed_moves = [how[support, a] for a in range(1 << depth)]
    for k in range(depth - 1, -1, -1):
        prev = {}
        for ids in combinations(range(45), k):
            rows = []
            for a in range(1 << k):
                candidates = []
                for j in range(45):
                    if j in ids:
                        continue
                    nxt, x = child(ids, j, a, 0)
                    _, y = child(ids, j, a, 1)
                    candidates.append((values[nxt][x] + values[nxt][y], j))
                cost, j = min(candidates)
                rows.append(cost)
                how[ids, a] = j
            prev[ids] = rows
        values = prev

    def tree(ids, a):
        j = how[ids, a]
        if len(ids) == depth:
            return j
        return dict(edge=E[j], keep=tree(*child(ids, j, a, 0)),
                    flip=tree(*child(ids, j, a, 1)))

    def detail(cost):
        return {"saving": str(Fraction((M @ at) - cost, sum(comb(45, k) * v for k, v in enumerate(at)))),
                "reaches": bool(20 * cost <= 17 * (M @ at))}

    return dict(deletions=list(actions),
                fixed=dict(**detail(best_fixed), edges=[E[i] for i in support], move=fixed_moves),
                adaptive=dict(**detail(values[()][0]), tree=tree((), 0)))


def witness(coeff, description):
    margin = 17 * M - 20 * coeff
    out = d.certify(margin, 1)
    return dict(**description, lower=out,
                endpoints=[str(Fraction(margin @ weights(k), 20 * 512**45)) for k in (31, 32, 33)],
                signed_margin_numerators=list(map(int, margin)))


def weights(k):
    return np.array([k**j * (512-k)**(45-j) for j in range(46)], dtype=object)


def check_tree(tree, ids=(), a=0):
    # Independent check of the selected path cost, in the order of questions.
    if isinstance(tree, int):
        return d.masses(ids, tree)[a]
    j = E.index(tuple(tree["edge"]))
    assert j not in ids
    return check_tree(tree["keep"], ids + (j,), a) + check_tree(
        tree["flip"], ids + (j,), a | (1 << len(ids)))


def assess(group, workers, depth, probes):
    representatives, images = orbit_maps(group, depth)
    assert len(group) == len(set(group))
    pairs = sorted({min(tuple(sorted((p[i], p[j]))) for p in group) for i, j in E})
    ctx = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(max_workers=min(workers, len(representatives)), mp_context=ctx) as pool:
        tables = list(pool.map(shell_table, representatives))
    out = dict(inspection_sets=len(images), representatives=len(tables),
               orbit_sizes=dict(Counter(Counter(i for i, _, _ in images.values()).values())),
               pairs=pairs, rates={})
    assert sum(k*v for k, v in out["orbit_sizes"].items()) == comb(45, depth)
    for u in probes:
        at = weights(u)
        reps = [(v @ at).tolist() for v in tables]
        rules = [decide(reps, images, actions, at, depth) for actions in [tuple(range(10)), *pairs]]
        for r in rules:
            val = Fraction((M - check_tree(r["adaptive"]["tree"])) @ at, 512**45)
            assert val == Fraction(r["adaptive"]["saving"])
            f = r["fixed"]
            labels = tuple(E.index(tuple(e)) for e in f["edges"])
            total = sum(d.masses(labels, i)[a] for a, i in enumerate(f["move"]))
            assert Fraction((M - total) @ at, 512**45) == Fraction(f["saving"])
        out["rates"][u] = rules
    return out


def row_candidates():
    # Test OR and parity on all subsets of row zero. Optimize the pair
    # at the left endpoint, then test the whole panel.
    tables = shell_table(tuple(range(9)))
    scaled = tables @ d.MAP[PANEL]
    total = scaled.sum(axis=0)
    assert np.array_equal(total, np.broadcast_to(total[0], total.shape))
    # subset sums for the event of no flips on a mask, and the same event
    # with "no" replaced by "an even number".
    sums, walsh = scaled.copy(), scaled.copy()
    for j in range(9):
        a = np.array([i for i in range(512) if (i >> j) & 1 == 0])
        b = a ^ (1 << j)
        sums[b] += sums[a]
        walsh[a], walsh[b] = walsh[a] + walsh[b], walsh[a] - walsh[b]
    full = M @ d.MAP[PANEL]
    targets = [20 * comb(45, j) * 512**45 for j in range(46)]
    result = {}
    for kind in ("any", "product"):
        for k in range(1, 10):
            opts = []
            for ids in combinations(range(9), k):
                mask = sum(1 << j for j in ids)
                if kind == "any":
                    pos = sums[511 ^ mask]
                else:
                    assert not ((total + walsh[mask]) % 2).any()
                    pos = (total + walsh[mask]) // 2
                # At the lower endpoint the best pair minimizes the positive
                # branch and maximizes it for the complementary branch.
                i, j = int(np.argmin(pos[:, 0])), int(np.argmax(pos[:, 0]))
                slack = 17 * full - 20 * (total[0] + pos[i] - pos[j])
                opts.append((int(slack[0]), ids, i, j, slack))
            val, ids, i, j, slack = max(opts, key=lambda r: r[0])
            if val < 0:
                continue
            guaranteed = min(Fraction(s, t) for s, t in zip(slack, targets))
            if guaranteed < 0:
                continue
            branches = shell_table(ids)

            def positive(a):
                return a == 0 if kind == "any" else a.bit_count() % 2 == 0

            cost = sum(row[i if positive(a) else j] for a, row in enumerate(branches))
            v = witness(cost, dict(edges=[E[x] for x in ids], delete=[i, j]))
            assert Fraction(v["lower"]["31-33/512"]) == guaranteed
            result[kind] = v
            break
    assert set(result) == {"any", "product"}
    return result


def four_inspections(group, workers):
    # Optimize an unrestricted Boolean function of four *preselected* signs
    # (including mixed-row sets), also requiring the function to be parity
    # in a second optimization. A pair is chosen before making observations.
    reps, images = orbit_maps(group, 4)
    sizes = Counter(i for i, _, _ in images.values())
    del images
    ctx = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(max_workers=min(workers, len(reps)), mp_context=ctx) as pool:
        tables = list(pool.map(shell_table, reps, chunksize=4))
    result = {}
    for u in (31, 32):
        at = weights(u)
        best, count = {}, Counter()
        for t, (ids, v) in enumerate(zip(reps, tables)):
            costs = v @ at
            even = np.array([a for a in range(16) if not a.bit_count() % 2])
            base = costs.sum(axis=0)
            assert len(set(base)) == 1
            pos = costs[even].sum(axis=0)
            i, j = int(np.argmin(pos)), int(np.argmax(pos))
            prod = base[0] + pos[i] - pos[j], i, j
            bit = min((np.minimum(costs[:, i], costs[:, j]).sum(), i, j)
                      for i, j in E)
            for name, (c, i, j) in (("product", prod), ("bit", bit)):
                if 20 * c <= 17 * (M @ at):
                    count[name] += sizes[t]
                if name not in best or c < best[name][0]:
                    if name == "product":
                        actions = [i if a in even else j for a in range(16)]
                    else:
                        actions = [i if row[i] <= row[j] else j for row in costs]
                    best[name] = c, t, actions
        result[u] = {}
        for name, (c, t, actions) in best.items():
            total = sum(row[i] for i, row in zip(actions, tables[t]))
            assert total @ at == c
            result[u][name] = witness(total, dict(eligible=count[name],
                edges=[E[k] for k in reps[t]], move=actions, saving=str(Fraction((M @ at) - c, 512**45))))
    return dict(representatives=len(reps), inspection_sets=sum(sizes.values()), rates=result)


def projection(rule, point):
    ids = tuple(E.index(tuple(e)) for e in rule["edges"])
    at = weights(point)
    left, right = rule["delete"]
    t = np.stack([d.masses(ids, j) @ at for j in (left, right)], axis=1)
    # Covariance with the bit "no" (or even) is computed outside this
    # function. Return the coefficients for the cost difference.
    diff = t[:, 1] - t[:, 0]
    assert diff.sum() == 0

    def mean(mask):
        return Fraction(sum(x * (-1)**((a & mask).bit_count()) for a, x in enumerate(diff)), 512**45)
    return ids, mean, [mean(1 << j) for j in range(len(ids))]


def decompose(rules):
    out = {}
    point = 32
    keep = Fraction(512 - point, 512)
    for k, rule in rules.items():
        ids, mean, single = projection(rule, point)
        if k == "product":
            actual = mean((1 << len(ids)) - 1) / 2
            predicted = sum(single) * (2 * keep - 1)**(len(ids) - 1) / 2
        else:
            actual = sum(mean(mask) for mask in range(1 << len(ids))) / (1 << len(ids))
            predicted = sum(single) * keep**(len(ids) - 1) / 2
        out[k] = dict(actual=str(actual), linear=str(predicted), remainder=str(actual - predicted),
                      single_covariances=[str(x) for x in single])
    return out


def solve(folder, table, old, workers, reuse):
    global M
    group = list(symmetries(table["full"]))
    with np.load(folder / "polynomials_10.npz") as f:
        assert list(map(int, f["reps"][table["full_index"]])) == table["full"]
        M = f["coeff"][:, table["full_index"]].astype(object)
    with np.load(folder / "polynomials_9.npz") as f:
        d.INDEX = {certificate(tuple(map(int, b))): i for i, b in enumerate(f["reps"])}
        assert len(d.INDEX) == 2038
        d.PADDED = np.array([np.convolve(v.astype(object), [comb(9, j) for j in range(10)])
                             for v in f["coeff"].T])
    d.MAP = {p: transform(45, *p) for p in d.PANELS}
    d.SURVIVOR = [delete(table["full"], i) for i in range(10)]
    assert Fraction(M @ weights(32), 512**45) == Fraction(table["score"])
    if reuse is None:
        triple = assess(group, workers, 3, (31, 32))
        four = four_inspections(group, workers)
    else:
        saved = json.loads(reuse.read_text())
        assert saved["symmetries"] == len(group)
        triple = saved["triple"]
        four = saved["four"]
        for part in (triple, four):
            part["rates"] = {int(u): r for u, r in part["rates"].items()}
    for name, label in [("fixed", "predetermined"), ("adaptive", "adaptive")]:
        assert Fraction(triple["rates"][32][0][name]["saving"]) == Fraction(
            table["depths"][2][label]["saving"])
    row = row_candidates()
    assert row["any"]["signed_margin_numerators"] == four["rates"][31]["bit"]["signed_margin_numerators"]
    assert len(row["product"]["edges"]) == 5
    assert not four["rates"][31]["product"]["eligible"]
    assert not triple["rates"][31][0]["adaptive"]["reaches"]
    assert not any(r["fixed"]["reaches"] for r in triple["rates"][32][1:])
    assert any(r["adaptive"]["reaches"] for r in triple["rates"][32][1:])
    if reuse:
        # The edges in memory are tuples, and JSON arrays decode as lists.
        assert json.loads(json.dumps(row["product"])) == saved["row"]["product"]
    report = dict(symmetries=len(group), triple=triple, four=four, row=row)
    report["adaptive_three"] = witness(check_tree(table["depths"][2]["adaptive"]["tree"]), {})
    for name in ("triple", "short_product", "parity", "any"):
        coeff = np.array(old["witnesses"][name]["signed_margin_numerators"], dtype=object)
        assert Fraction(coeff @ weights(32), 20 * 512**45) == (
            Fraction(old["witnesses"][name]["saving"]) - Fraction(table["target"]))
    report["projection"] = decompose(row)
    for name, record in report["projection"].items():
        assert Fraction(record["actual"]) == Fraction(
            row[name]["endpoints"][1]) + Fraction(table["target"]) - Fraction(table["fixed"]["saving"])
    return report


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("record", type=Path)
    p.add_argument("interval", type=Path)
    p.add_argument("--workers", type=int, default=32)
    p.add_argument("--reuse", type=Path, help="Read just the triple and quadruple census from this result")
    a = p.parse_args()
    print(json.dumps(solve(a.folder, json.loads(a.record.read_text()),
                           json.loads(a.interval.read_text()), a.workers, a.reuse), indent=2))
