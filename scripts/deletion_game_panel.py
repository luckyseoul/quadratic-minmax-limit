"""Held-out policy comparison using a fixed prefix of matched starts.

The first 1024 seeds at each order contribute *both* the clean-search
and low-noise-search record board. Neither arm is filtered by success.
A mask is shared across the two arms of one seed only. q = 1/64.
"""
from argparse import ArgumentParser
from pathlib import Path
import time

import numpy as np

from deletion_game_common import as_matrix, c4_by_vertex, edges
from deletion_game_gpu import compute, draws, restrict


def read_matched(path, n, reps):
    table = {}
    for line in path.read_text().splitlines():
        order, arm, rep, seed, moves, size, initial, record, _, _, *a = map(int, line.split())
        if order == n and arm in (0, 1) and rep < reps:
            assert (rep, arm) not in table and seed == 21000000 + 10000 * n + rep
            assert record <= initial and len(a) == n and moves * size == 3072
            as_matrix(a)
            table[rep, arm] = (a, record)
    ordered = [table[k, arm] for k in range(reps) for arm in (0, 1)]
    assert len(ordered) == len(table)
    return np.asarray([a for a, s in ordered], np.uint32), np.asarray([s for a, s in ordered])


def clean_costs(a, record):
    n = a.shape[1]
    score, count, least, saved, _, _ = compute(a, "play")
    assert np.array_equal(score, record)
    sub = np.stack([restrict(a, i) for i in range(n)], axis=1)
    raw, delta = compute(sub.reshape(-1, n - 1), "moves")
    assert np.all(raw.reshape(-1, n) + saved == score[:, None])
    # Cost conditional on <=1 flip among surviving edges, times a fixed
    # denominator. Adding the same term for every label does not matter.
    single = (63 + delta.shape[1]) * raw + delta.sum(axis=1)
    cycle = np.stack([c4_by_vertex(x) for x in a])
    return dict(record=score, count=count, least=least, clean=-saved,
                one=single.reshape(-1, n), cycles=-cycle)


def chosen_sub(boards, label):
    # A different restriction may be selected for each record board.
    m, t, n = boards.shape
    sub = np.empty((m, t, n - 1), np.uint32)
    for i in np.unique(label):
        r = label == i
        sub[r] = restrict(boards[r].reshape(-1, n), int(i)).reshape(-1, t, n - 1)
    return sub


def play(a, rep0, copies):
    m, n = a.shape
    total = 256 + 1024
    # Unlike the pilot, each start gets its own stream. Keep selection
    # masks separate from evaluation masks even across the two arms.
    mask = np.stack([draws(n, 1, 100000 + k, total)
                     for k in range(rep0, rep0 + m // copies)])
    boards = a[:, None, :] ^ np.repeat(mask, copies, axis=0)
    score, count, least, saved, deficit, _ = compute(boards.reshape(-1, n), "play")
    scores = score.reshape(m, total)
    z = saved.reshape(m, total, n)
    val = z[:, :256].sum(axis=1)
    label = val.argmax(axis=1)
    sub = chosen_sub(boards, label)
    raw, delta = compute(sub[:, :256, :].reshape(-1, n - 1), "moves")
    assert np.array_equal(raw.reshape(m, 256) + z[np.arange(m), :256, label], scores[:, :256])
    d = delta.reshape(m, 256, -1).sum(axis=1)
    # Index zero means leave the restriction alone. Prefer it on ties.
    move = np.column_stack([np.zeros(m, dtype=int), d]).argmin(axis=1)
    for j in np.flatnonzero(move):
        u, v = edges(n - 1)[move[j] - 1]
        sub[j, 256:, u] ^= 1 << v
        sub[j, 256:, v] ^= 1 << u
    test = z[:, 256:]
    fixed = test[np.arange(m), :, label]
    edited = scores[:, 256:] - compute(sub[:, 256:, :].reshape(-1, n - 1)).reshape(m, -1)
    assert np.array_equal(fixed[move == 0], edited[move == 0])
    h = least.reshape(m, total, n)[:, 256:]
    lost = deficit.reshape(m, total, n)[:, 256:]
    return dict(trained=-val, label=label, move=move, score=scores[:, 256:].sum(axis=1),
                test=test.sum(axis=1), adaptive=test.max(axis=2).sum(axis=1),
                edited=edited.sum(axis=1), pairs=count.reshape(m, total)[:, 256:].sum(axis=1),
                least_sum=h.sum(axis=(1, 2)), positive=(lost > 0).sum(axis=(1, 2)),
                deficit_sum=lost.sum(axis=(1, 2)))


def main():
    ap = ArgumentParser()
    ap.add_argument("--matched", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--reps", type=int, default=1024)
    args = ap.parse_args()
    args.out.mkdir(exist_ok=False)
    assert 1 <= args.reps <= 4096
    start = time.monotonic()
    for n in range(15, 23):
        a, record = read_matched(args.matched, n, args.reps)
        info = clean_costs(a, record)
        blocks = []
        for i in range(0, len(a), 64):
            blocks.append(play(a[i:i+64], i // 2, 2))
            if (i + 64) % 512 == 0:
                print("played", n, i + 64, "elapsed", round(time.monotonic()-start, 1), flush=True)
        stats = {k: np.concatenate([b[k] for b in blocks]) for k in blocks[0]}
        with (args.out / f"panel_{n}.npz").open("xb") as f:
            np.savez_compressed(f, **info, **stats)


if __name__ == "__main__":
    main()
