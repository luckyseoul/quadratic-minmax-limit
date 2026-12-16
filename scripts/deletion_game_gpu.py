"""Out-of-sample scoring and paired deletion/repair experiments on CUDA.

Run from the staged project root. Only the pilot supplies candidates.
The matched control run is independent of all policy choices here.
"""
from argparse import ArgumentParser
from collections import defaultdict
from functools import cache
import json
from pathlib import Path
import time

import cupy as cp
import numpy as np

from deletion_game_common import (
    as_masks, as_matrix, delete, edges, flip, one_flip_sums, predictor_costs,
    respond, spins,
)

RATES = (1, 4, 8)  # numerators over 64
ROOT_SEED = 4150617


@cache
def kernels(n):
    assert 9 <= n <= 24
    source = Path(__file__).with_name("deletion_game.cu").read_text()
    module = cp.RawModule(code=f"#define N {n}\n" + source,
                          options=("--std=c++17",))
    return tuple(module.get_function(k) for k in ("scores", "near_edges", "recovery"))


def chunk(n):
    # Limit transient per-device energy storage to 256 MiB.
    return min(8192, 1 << (28 - n))


def engine(boards, mode):
    m, n = boards.shape
    assert 0 < m <= chunk(n)
    compute, near, recovery = kernels(n)
    grid = (1 << (n - 9), m)
    threads = (256,)
    a = cp.asarray(boards, dtype=cp.uint32, order="C")
    q = cp.empty((m, 1 << (n - 1)), dtype=cp.int16)
    best = cp.zeros(m, dtype=cp.int32)
    compute(grid, threads, (a, q, best))
    if mode == "scores":
        return best.get()
    if mode == "moves":
        masks = cp.zeros((m, 2, n), dtype=cp.uint32)
        near(grid, threads, (a, q, best, masks))
        flags = masks.get()
        i, j = np.asarray(edges(n)).T
        opp = ((flags[:, :, i] >> j) & 1)
        diff = np.where(opp[:, 0], 2, np.where(opp[:, 1], 0, -2))
        return best.get(), diff
    assert mode == "play"
    out = cp.zeros((m, 3 * n + 1), dtype=cp.int32)
    recovery(grid, threads, (a, q, best, out))
    data = out.get()
    score = best.get()
    count = data[:, 0]
    key, complement, fields = np.split(data[:, 1:], 3, axis=1)
    saved = score[:, None] - key // 1024
    deficit = score[:, None] - (key % 1024)
    least = n - complement
    assert (count > 0).all()
    assert np.array_equal(2 * score * count, fields.sum(axis=1))
    assert (saved >= 0).all() and (saved <= least).all()
    assert (fields >= count[:, None] * least).all()
    assert np.array_equal(deficit == 0, saved == least)
    assert (deficit >= 0).all() and (deficit <= saved).all()
    return score, count, least, saved, deficit, fields


def compute(boards, mode="scores"):
    n = boards.shape[1]
    batches = [engine(boards[i:i + chunk(n)], mode)
               for i in range(0, len(boards), chunk(n))]
    if mode == "scores":
        return np.concatenate(batches)
    return tuple(np.concatenate(z) for z in zip(*batches, strict=True))


def draws(n, rate, split, total):
    rng = np.random.default_rng([ROOT_SEED, n, rate, split])
    u = rng.integers(64, size=(total, n * (n - 1) // 2), dtype=np.uint8)
    mask = np.zeros((total, n), dtype=np.uint32)
    for e, (i, j) in enumerate(edges(n)):
        bit = (u[:, e] < rate).astype(np.uint32)
        mask[:, i] |= bit << j
        mask[:, j] |= bit << i
    return mask


def noisy(a, mask):
    return np.array(a, dtype=np.uint32) ^ mask


def restrict(mask, i):
    sub = np.delete(mask, i, axis=1)
    lo = (1 << i) - 1
    return (sub & lo) | ((sub >> (i + 1)) << i)


def candidates(folder):
    result = defaultdict(dict)
    for file in sorted(folder.glob("*.txt")):
        for line in file.read_text().splitlines():
            n, rate, rep, seed, rounds, batch, start, end, step, clean, *a = map(int, line.split())
            assert n == len(a) and end <= start and 0 <= step < rounds
            assert seed not in result[n]
            as_matrix(a)
            result[n][seed] = (tuple(a), clean)
    # Additional stored witnesses for n=11..13,15. No old search is repeated.
    from one_vertex_minimiser_extension_table import REPS, KNOWN_M, decode
    for n in (11, 12, 13):
        for j, code in enumerate(REPS[n]):
            result[n][-1-j] = (as_masks(decode(n, code)), KNOWN_M[n])
    stored = json.loads(Path("evidence/K15_exact_minimizer_20260911.json").read_text())
    result[15][-1] = (as_masks(stored["A"]), stored["Phi"])
    return result


def parity(n, subset):
    scores = compute(np.array([a for a, c in subset.values()], np.uint32))
    assert scores.tolist() == [c for a, c in subset.values()]
    a = subset[min(subset)][0]
    b = subset[max(subset)][0]
    boards = np.array([a, b], dtype=np.uint32)
    maxima, counts, fields, gains, deficit, summed = compute(boards, "play")
    scores2, deltas = compute(boards, "moves")
    assert np.array_equal(maxima, scores2)
    trial = [flip(a, i, j) for i, j in edges(n)]
    assert np.array_equal(compute(np.asarray(trial, np.uint32)), maxima[0] + deltas[0])
    # Independent CPU response on selected orders. At the largest orders
    # verify signed maxima with a separate tiled matrix calculation.
    if n <= 17:
        for j, row in enumerate((a, b)):
            assert respond(row) == (maxima[j], counts[j], tuple(fields[j]), tuple(gains[j]))
            x = spins(n)
            w = x * (x @ as_matrix(row).astype(np.int16))
            q = w.sum(axis=1) // 2
            win = abs(q) == maxima[j]
            assert np.array_equal((w[win] * np.sign(q[win, None])).sum(axis=0), summed[j])
            for i in range(n):
                ok = abs(q - w[:, i]) == maxima[j] - gains[j, i]
                assert abs(q[ok]).max() + deficit[j, i] == maxima[j]
    else:
        matrix = as_matrix(b).astype(np.int16)
        high = 0
        for k in range(0, 1 << (n - 1), 16384):
            x = (1 - 2 * ((np.arange(k, k + 16384)[:, None] >> np.arange(n)) & 1)).astype(np.int16)
            high = max(high, abs(((x @ matrix) * x).sum(axis=1)).max() // 2)
        assert high == maxima[1]
    print("agreed", n, len(subset), "clean boards and", len(trial), "moves", flush=True)


def select(subset, n, rate):
    # Paired noise masks within each tournament, disjoint across rounds.
    ids = sorted(subset)
    log = []
    for split, size, retain in ((1, 384, 6), (2, 4096, 1)):
        mask = draws(n, rate, split, size)
        scores = []
        for key in ids:
            scores.append([int(compute(noisy(subset[key][0], mask)).sum()), key])
        scores.sort()
        ids = [key for s, key in scores[:retain]]
        log.append({"size": size, "sum_and_seed": scores})
    return ids[0], log


def pick_repairs(a, rate, i):
    # Generate a chain of edits on the fixed restriction using fresh
    # masks per step. A disjoint batch decides how far to proceed.
    n = len(a)
    cur = delete(a, i)
    path = [cur]
    used = set()
    for step in range(6):
        mask = restrict(draws(n, rate, 10 + step, 1536), i)
        _, delta = compute(noisy(cur, mask), "moves")
        total = delta.sum(axis=0)
        j = min((j for j in range(len(total)) if j not in used), key=lambda j: total[j])
        used.add(j)
        cur = flip(cur, *edges(n - 1)[j])
        path.append(cur)
    test = restrict(draws(n, rate, 20, 4096), i)
    scores = [int(compute(noisy(c, test)).sum()) for c in path]
    return path, scores, int(np.argmin(scores))


def game(n, rate, subset, previous, out):
    start = time.monotonic()
    key, log = select(subset, n, rate)
    a, clean = subset[key]
    raw, single = one_flip_sums(a)
    costs = predictor_costs(a, rate, 64, raw, single)
    # Validation is the only data used to select the label for repairs.
    mask = draws(n, rate, 3, 8192)
    _, _, _, val, _, _ = compute(noisy(a, mask), "play")
    costs["trained"] = (-val.sum(axis=0)).tolist()
    i = int(np.argmin(costs["trained"]))
    path, repair_scores, j = pick_repairs(a, rate, i)
    # Holdout: evaluate fixed choices, random template, and all adaptive
    # outcomes on fresh boards. Restrict the very same flips for repairs.
    total = 65536 if n <= 18 else 32768
    mask = draws(n, rate, 100, total)
    score, count, least, saved, deficit, fields = compute(noisy(a, mask), "play")
    sub = restrict(mask, i)
    repaired = score - compute(noisy(path[j], sub))
    if j == 0:
        assert np.array_equal(repaired, saved[:, i])
    if previous:
        alternative = score - compute(noisy(previous, sub))
    else:
        alternative = np.empty(0, dtype=np.int32)
    # A fair template independent in each play remains fair after noise.
    uniform = draws(n, 32, 101 + rate, total)
    base = compute(noisy(a, uniform), "play")
    result = {"n": n, "rate": rate, "seed": key, "masks": list(a), "clean": clean,
              "selection": log, "cost": costs, "label": i, "repairs": path,
              "repair_sums": repair_scores, "chosen_steps": j,
              "previous": previous, "trials": total}
    prefix = out / f"n{n}-r{rate}"
    with prefix.with_suffix(".json").open("x") as f:
        json.dump(result, f, separators=(",", ":"), sort_keys=True)
        f.write("\n")
    with prefix.with_suffix(".npz").open("xb") as f:
        np.savez_compressed(f, score=score.astype("u1"), count=count,
                            least=least.astype("u1"), saved=saved.astype("u1"),
                            deficit=deficit.astype("u1"), fields=fields,
                            repaired=repaired.astype("i2"), alternative=alternative.astype("i2"),
                            control_score=base[0].astype("u1"), control_count=base[1],
                            control_least=base[2].astype("u1"), control_saved=base[3].astype("u1"),
                            control_deficit=base[4].astype("u1"))
    print("played", n, rate, total, "clean", clean, "best label", i, "edits", j,
          "elapsed", round(time.monotonic() - start, 2), flush=True)
    return a


def main():
    ap = ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--pilot", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(exist_ok=False)
    print("runtime", cp.__version__, cp.cuda.runtime.runtimeGetVersion(), np.__version__,
          cp.cuda.runtime.getDeviceProperties(0)["name"], flush=True)
    by_n = candidates(args.pilot)
    assert sum(map(len, by_n.values())) == 972 + 7
    previous = {}
    for n in range(11, 23):
        parity(n, by_n[n])
        for rate in RATES:
            previous[rate] = game(n, rate, by_n[n], previous.get(rate), args.out)


if __name__ == "__main__":
    main()
