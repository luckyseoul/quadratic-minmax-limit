"""Distance in edge reversals from any order-10 optimizer deletion
to the first survivor attaining 3 M / 20. Compute at q = 1/16.
Inputs are the retained shell polynomials. Exact integers throughout.
"""
from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np

from deletion_game_common import delete, edges, flip
from deletion_game_exact import apply_weights, certificate


def minimum_distance(folder):
    x = np.load(folder / "polynomials_10.npz")
    y = np.load(folder / "polynomials_9.npz")
    p = apply_weights(x["coeff"], 1, 16)
    score = apply_weights(y["coeff"], 1, 16) * (16 ** 9)
    den = 16 ** 45
    opt = min(p)
    winners = [i for i, s in enumerate(p) if s == opt]
    assert len(winners) == 1
    a = tuple(map(int, x["reps"][winners[0]]))
    reaches = {i for i, s in enumerate(score) if 20*(opt - s) >= 3*opt}
    assert reaches
    lookup = {certificate(tuple(map(int, r))): i for i, r in enumerate(y["reps"])}
    assert len(lookup) == len(score)

    # A shortest path in the quotient lifts one edge at a time, since
    # switching and permutations commute with flips up to relabeling.
    todo, visited, layers = {}, set(), []
    for i in range(10):
        b = delete(a, i)
        j = lookup[certificate(b)]
        assert j == x["delete"][winners[0], i]
        todo.setdefault(j, (b, i, []))
    while True:
        high = min(score[j] for j in todo)
        layers.append(dict(distance=len(layers), count=len(todo), best_saving=opt-high))
        if reaches.intersection(todo):
            sel = min(todo, key=lambda j: score[j])
            b, i, path = todo[sel]
            break
        visited.update(todo)
        nxt = {}
        for row, i, path in todo.values():
            for e in edges(9):
                new = flip(row, *e)
                j = lookup[certificate(new)]
                if j not in visited:
                    nxt.setdefault(j, (new, i, path + [e]))
        todo = nxt
        assert todo
    assert len(path) + 1 == len(layers)
    assert all(20*t["best_saving"] < 3*opt for t in layers[:-1])
    assert 20*layers[-1]["best_saving"] >= 3*opt
    replay = delete(a, i)
    record = []
    for e in [None] + path:
        if e is not None:
            replay = flip(replay, *e)
        j = lookup[certificate(replay)]
        record.append(dict(edge=e, index=j, saving=opt - score[j]))
    assert replay == b
    return dict(q=[1,16], den=den, optimum=opt, full_index=winners[0], full=a,
                good_classes=sorted(reaches), optimal_saving=opt-min(score),
                layers=layers, deletion=i, survivor=b, path=record)


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("folder", type=Path)
    args = ap.parse_args()
    print(json.dumps(minimum_distance(args.folder), indent=2))
