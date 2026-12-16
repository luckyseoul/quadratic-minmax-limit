"""Check all pair training decisions and summarize disjoint holdout games."""
from argparse import ArgumentParser
import gzip
from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np

from deletion_game_report import check, summarize


def audit(train, test):
    lines = iter(train.splitlines())
    n, rate, label, batch, trials, count = map(int, next(lines).split())
    d = comb(n-1, 2)
    assert count == 1+d+comb(d, 2) and trials == 4*batch
    assert 0 <= label < n and rate == (4 if n == 10 else 1)
    pairs = np.array(list(combinations(range(d), 2)), dtype=int)
    current = []
    candidates = [[]]
    margins = []
    for step in range(4):
        raw = np.fromstring(next(lines), dtype=np.int64, sep=" ")
        picked, cost = int(raw[0]), raw[1:]
        assert cost.shape == (count,)
        first, second = cost[1:1+d], cost[1+d:]
        assert np.max(abs(first-cost[0])) <= 2*batch
        assert np.max(abs(second[:, None]-first[pairs])) <= 2*batch
        assert np.all((cost-cost[0]) % 2 == 0)
        use = np.flatnonzero(~np.isin(pairs, current).any(axis=1))
        j = int(use[np.argmin(second[use])])
        assert 1+d+j == picked
        if step == 0:
            candidates.append([int(np.argmin(first))])
        current = current+pairs[j].tolist()
        candidates.append(current)
        margins.append(int(cost[0]-cost[picked]))
    valid, sel = map(int, next(lines).split())
    assert valid == max(256, 2*batch)
    totals = []
    for path in candidates:
        total, length, *edits = map(int, next(lines).split())
        assert length == len(path) and edits == path
        totals.append(total)
    assert next(lines, None) is None and sel == np.argmin(totals)
    data = np.fromstring(test, dtype=np.int64, sep=" ").reshape(trials, 7)
    assert np.all((data[:, 0]-comb(n, 2)) % 2 == 0)
    scores, costs = data[:, 0], data[:, 1:]
    assert np.all((costs-comb(n-1, 2)) % 2 == 0)
    assert np.all((scores >= costs[:, 0]) & (scores-costs[:, 0] <= n-1))
    for a, b in ((0, 1), (0, 2), (2, 3), (3, 4), (4, 5)):
        assert np.max(abs(costs[:, b]-costs[:, a])) <= 2*(len(candidates[b])-len(candidates[a]))
    target = 1.5*scores/n
    stats = dict(target=target, fixed=scores-costs[:, 0], chosen=scores-costs[:, sel],
                 gain=costs[:, 0]-costs[:, sel], margin=scores-costs[:, sel]-target)
    for j, path in enumerate(candidates[1:], 1):
        stats["gain_at_"+str(len(path))] = costs[:, 0]-costs[:, j]
    return dict(n=n, rate=rate, label=label, batch=batch, paths=candidates,
                train_savings=margins, validation=valid, validation_sums=totals, selected=sel,
                test=trials, statistics=summarize(stats))


def main():
    ap = ArgumentParser()
    ap.add_argument("evidence", type=Path)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    p = args.evidence
    folder = p/"pairs"

    def read(path):
        return gzip.decompress((folder/(path.name+".gz")).read_bytes())

    check(p/"runs/pairs.outputs", read)
    large = json.loads((p/"summary/large.json").read_text())["orders"]
    full = json.loads((p/"exact/distance.json").read_text())
    bank = {int(row.split()[0]): list(map(int, row.split()[2:]))
            for row in (p/"large/bank.txt").read_text().splitlines()}
    orders = {}
    totals = dict(test=0, train=0, validation=0, pair_scores=0, evaluations=0)
    for line in (folder/"schedule.txt").read_text().splitlines():
        n, r, label, batch, trials, *board = map(int, line.split())
        if n == 10:
            assert board == full["full"] and label == full["deletion"]
        else:
            assert board == bank[n] and label == large[f"n{n}-r1"]["label"]
        out = audit(read(Path(f"n{n}.train")), read(Path(f"n{n}.test")))
        assert [out[k] for k in ("n", "rate", "label", "batch", "test")] == [n, r, label, batch, trials]
        assert str(n) not in orders
        orders[str(n)] = out
        totals["test"] += trials
        totals["train"] += 4*batch
        totals["validation"] += out["validation"]
        totals["pair_scores"] += 4*batch*comb(comb(n-1, 2), 2)
        totals["evaluations"] += 4*batch+6*out["validation"]+7*trials
    assert list(map(int, orders)) == [10, *range(15, 33)]
    result = dict(totals=totals, orders=orders)
    if args.out:
        with args.out.open("x") as f:
            json.dump(result, f, indent=1, sort_keys=True)
            f.write("\n")
    else:
        assert result == json.loads((p/"summary/pairs.json").read_text())
    print(totals)


if __name__ == "__main__":
    main()
