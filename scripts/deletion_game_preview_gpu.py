"""Independent two-stage games on the stored boards using the V100."""
from argparse import ArgumentParser
import json
from pathlib import Path
import time

import cupy as cp
import numpy as np

from deletion_game_common import as_matrix, edges, respond
from deletion_game_gpu import compute


def masks(n, u, v, rng, size):
    bits = rng.integers(0, v, size=(size, len(edges(n))), dtype=np.uint16) < u
    mat = np.zeros((size, n), dtype=np.uint32)
    for h, (i, j) in enumerate(edges(n)):
        x = bits[:, h].astype(np.uint32)
        mat[:, i] |= x << j
        mat[:, j] |= x << i
    return mat


def play(a, rate, div, size, draws, out):
    n = len(a)
    v = 64*div
    u, w = rate*(div-1), v-2*rate
    assert rate*w+u*(v-2*rate) == v*w*rate//64
    rng = np.random.default_rng([123423811, n, rate, div])
    prefix = a ^ masks(n, rate, v, rng, size)
    path = out/f"n{n}-r{rate}-d{div}"
    each = 4*n+draws*(n+2)
    buf = np.empty((size, each), np.uint8)
    buf[:, :4*n] = prefix.astype("<u4").view(np.uint8)
    for start in range(0, size, 32):
        x = prefix[start:start+32]
        boards = np.repeat(x, draws, axis=0) ^ masks(n, u, w, rng, len(x)*draws)
        score, count, least, saved, _, _ = compute(boards, "play")
        if start == 0:
            assert respond(tuple(map(int, boards[0]))) == (
                score[0], count[0], tuple(least[0]), tuple(saved[0]))
        assert score.max() <= n*(n-1)//2 and saved.max() < n
        data = np.column_stack((score & 255, score >> 8, saved))
        buf[start:start+len(x), 4*n:] = data.reshape(len(x), -1)
    with path.with_suffix(".bin").open("xb") as f:
        buf.tofile(f)
    print(path, size, draws, round(time.monotonic(), 1), flush=True)


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("bank", type=Path)
    ap.add_argument("exact", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    args.out.mkdir(exist_ok=False)
    print(np.__version__, cp.__version__, cp.cuda.runtime.runtimeGetVersion(),
          cp.cuda.runtime.getDeviceProperties(0)["name"], flush=True)
    rows = {10: json.loads(args.exact.read_text())["full"]}
    for line in args.bank.read_text().splitlines():
        k, _, *row = map(int, line.split())
        if 15 <= k <= 18:
            rows[k] = row
    assert sorted(rows) == [10, 15, 16, 17, 18]
    for n, a in rows.items():
        as_matrix(a)
        for rate in [1, 4]:
            for div in [n, 2]:
                play(np.asarray(a, np.uint32), rate, div, 8192, 128, args.out)
