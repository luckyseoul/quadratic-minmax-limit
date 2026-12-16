"""Audit exact breakpoint accounting and summarize paired weighted trials."""
from argparse import ArgumentParser
import gzip
import json
from pathlib import Path

import numpy as np
from deletion_game_report import check, mean_se


def summarize(path, n):
    runs = [[], [], []]
    intervals = (0, 4, 8, 12, 14, 15, 16)
    with gzip.open(path, "rt") as f:
        for idx, line in enumerate(f):
            data = iter(map(int, line.split()))
            assert next(data) == idx and 0 <= next(data) < n
            for j, row in enumerate(runs):
                score, saving, least, loss, count, length = [next(data) for _ in range(6)]
                assert 0 <= loss <= saving <= least < score and count > 0 and length > 0
                assert (loss == 0) == (least == saving)
                if not j:
                    assert all(v % (2**32) == 0 for v in (score, saving, least, loss))
                jumps = [(next(data), next(data)) for _ in range(length-1)]
                assert all(0 < a < b for a, b in jumps)
                assert all(a*d < b*c for (a, b), (c, d) in zip(jumps, jumps[1:]))
                assert sum(a for a, b in jumps) == least-saving
                assert sum(b-a for a, b in jumps) == loss
                by_time = [sum(a for a, b in jumps if low*b <= 16*a < high*b)
                           for low, high in zip(intervals, intervals[1:])]
                assert sum(by_time) == least-saving
                row.append((score, saving, least, loss, *by_time, count > 1, length-1))
            assert next(data, None) is None
    out = []
    base = np.asarray(runs[0], dtype=float)
    assert len(base) == (16384 if n <= 20 else 8192 if n <= 22 else 4096 if n <= 24 else 2048)
    for j, row in enumerate(runs):
        d = np.asarray(row, dtype=float)
        score, saving, least, loss = (d[:, :4]/2**32).T
        target = 1.5*score/n
        stats = dict(score=score, saving=saving, target=target, margin=saving-target,
                     recovery=2*score/n-saving, least=least, ties=2*score/n-least,
                     interior=least-saving, deficit=loss, multi=d[:, -2], switches=d[:, -1],
                     after_three_quarters=d[:, 7:10].sum(axis=1)/2**32,
                     gain_over_unweighted=(d[:, 1]-base[:, 1])/2**32)
        out.append(dict(trials=len(row), epsilon=["0", "1/16", "1/4"][j],
                        statistics={key: mean_se(v) for key, v in stats.items()},
                        bins=[mean_se(v/2**32) for v in d[:, 4:-2].T]))
    return out


def main():
    ap = ArgumentParser()
    ap.add_argument("evidence", type=Path)
    ap.add_argument("--out", type=Path)
    arg = ap.parse_args()
    p = arg.evidence
    check(p/"runs/weights.outputs", lambda f: gzip.decompress((p/"weights"/(f.name+".gz")).read_bytes()))
    out = {str(n): summarize(p/f"weights/w{n}.txt.gz", n) for n in range(15, 27)}
    if arg.out:
        with arg.out.open("x") as f:
            json.dump(out, f, indent=1, sort_keys=True)
            f.write("\n")
    else:
        assert out == json.loads((p/"summary/weights.json").read_text())
    print(sum(r[0]["trials"] for r in out.values()), "paired triples")


if __name__ == "__main__":
    main()
