"""Fresh paired mask streams for testing the pair/triple score rule.

Read the next 512 matched starts without filtering. Training on each
board gets 256 masks, then 1024 independent draws measure the savings.
"""
from argparse import ArgumentParser
from pathlib import Path
import time

import numpy as np

from deletion_game_panel import clean_costs, play, read_matched


def main():
    ap = ArgumentParser()
    ap.add_argument("--matched", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(exist_ok=False)
    start = time.monotonic()
    for n in range(15, 23):
        a, record = read_matched(args.matched, n, 1536)
        a, record = a[2048:], record[2048:]
        assert len(a) == 1024
        info = clean_costs(a, record)
        blocks = []
        for i in range(0, len(a), 64):
            blocks.append(play(a[i:i+64], 1024 + i // 2, 2))
        stats = {k: np.concatenate([b[k] for b in blocks]) for k in blocks[0]}
        with (args.out / f"fresh_{n}.npz").open("xb") as f:
            np.savez_compressed(f, **info, **stats)
        print("played", n, len(a), "elapsed", round(time.monotonic()-start, 1), flush=True)


if __name__ == "__main__":
    main()
