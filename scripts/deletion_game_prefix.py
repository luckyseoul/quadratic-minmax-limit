"""How good can each prefix of a minimal repair look in isolation?

Read the exact retained polynomials. Rank the labeled prefixes by true
expected cost at q=1/16. Count regret and isolate shortest-path traps
using integers. Use the same switching classes as the original BFS.
"""
from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from itertools import combinations
from pathlib import Path
import json

import numpy as np

from deletion_game_common import delete, edges
from deletion_game_exact import apply_weights, certificate
from deletion_game_interval import signature, trials


def rank(folder):
    data = json.loads((folder/"distance.json").read_text())
    assert data["q"] == [1, 16]
    with np.load(folder/"polynomials_9.npz") as z:
        rows = [tuple(map(int, r)) for r in z["reps"]]
        p = apply_weights(z["coeff"], 1, 16)
    idx = {certificate(a): i for i, a in enumerate(rows)}
    assert len(idx) == len(rows)
    goal = data["good_classes"][0]
    assert [i for i, c in enumerate(p) if 20*c*16**9 <= 17*data["optimum"]] == [goal]
    sig = signature(rows[goal])
    assert sum(signature(a) == sig for a in rows) == 1
    out = []
    labels = edges(9)
    for i in range(10):
        a = delete(data["full"], i)
        root = idx[certificate(a)]
        if root in [item["root"] for item in out]:
            continue
        wins = []
        for edits, b in trials(a, 4):
            if signature(b) == sig:
                assert idx[certificate(b)] == goal
                wins.append(tuple(labels.index(e) for e in edits))
        assert len(wins) == 10
        results = []
        for k in (1, 2, 3):
            can_finish = {t for w in wins for t in combinations(w, k)}
            scores = {}
            for edits, b in trials(a, k):
                key = tuple(labels.index(e) for e in edits)
                scores[key] = int(p[idx[certificate(b)]])
            ordered = sorted(scores.values())
            threshold = min(scores[t] for t in can_finish)
            best = {t for t, s in scores.items() if s == ordered[0]}
            results.append(dict(size=k, tested=len(ordered), extendible=len(can_finish),
                                optimal=len(best), optimal_and_extendible=len(best & can_finish),
                                strictly_ahead=bisect_left(ordered, threshold),
                                tied_for_first_extendible=ordered.count(threshold),
                                rank_interval=[bisect_left(ordered, threshold)+1,
                                               bisect_right(ordered, threshold)],
                                improving=bisect_left(ordered, p[root]),
                                improving_and_extendible=sum(int(scores[t] < p[root])
                                                            for t in can_finish),
                                best_cost=ordered[0], best_extendible_cost=threshold))
        out.append(dict(root=root, deletion=i, original_cost=int(p[root]),
                        repairs=wins, prefixes=results))
    assert len(out) == 2
    return dict(q=[1,16], den=16**36, groups=out)


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("folder", type=Path)
    args = ap.parse_args()
    print(json.dumps(rank(args.folder), indent=2))
