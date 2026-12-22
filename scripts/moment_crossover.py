"""Certify a difference between changing the board and deleting a vertex."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import json
from pathlib import Path
import os

from moment_contact import UNIT, MASS, source, minor, hard, primal, fields
from moment_boxes import enclose


def law(a, p):
    """Distribute mass over Boolean winners. Give larger amplitudes to larger fields."""
    n = len(a)
    h = hard(a)
    winners = [(x, s, g) for x in range(1 << (n-1)) for s in (1, -1)
               if sum(g := fields(a, x, s)) == 2*h]
    assert min(min(g) for _, _, g in winners) >= 0
    base, extra = divmod(MASS, len(winners))
    weights = [base+int(i < extra) for i in range(len(winners))]
    # (20 g + 1) prevents giving a zero amplitude to a tied coordinate.
    means = [sum(m*(20*g[j]+1) for m, (_, _, g) in zip(weights, winners)) for j in range(n)]
    atoms = []
    for m, (x, s, g) in zip(weights, winners):
        vector = []
        for j, t in enumerate(g):
            # u^p * means[j] <= MASS*(20*g[j]+1)*UNIT^p
            left, right = 0, 1
            top = MASS*(20*t+1)*UNIT**p
            while right**p*means[j] <= top:
                right *= 2
            while right-left > 1:
                mid = (left+right)//2
                if mid**p*means[j] <= top:
                    left = mid
                else:
                    right = mid
            vector.append((1-2*(x >> j & 1))*left)
        atoms.append([m, s, vector])
    return primal(a, p, atoms)


def test(args):
    p, n, idx, a, pr, cap = args
    bound, nodes = enclose(a, p, pr, cap-Q(sum(pr), UNIT*p))
    return p, n, idx, bound, nodes


def main(path, workers):
    assert 1 <= workers <= len(os.sched_getaffinity(0))
    # Only the indicated upper bounds are used to produce the comparison.
    signs = {(n, j): a for n, j, _, a in source() if n == 10 or (n, j) == (9, 1975)}
    assert set(signs) == {(10, 30650), (10, 25983), (9, 1975)}
    assert all(hard(a) == n+3 for (n, j), a in signs.items())
    points = {7: ("12.25", "14.65"), 8: ("12.22", "14.44"), 9: ("12.20", "14.27")}
    data = {}
    with path.open() as f:
        for line in f:
            t = json.loads(line)
            data[t["p"], t["tag"]] = t["proof"]
    jobs = []
    for p, (u, v) in points.items():
        for n, i, target in [(9, 1975, u), (10, 30650, v)]:
            proof = data[p, f"{n}/{i}"]
            jobs.append((p, n, i, signs[n,i], proof["prices"], Q(target)))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        bounds = {(p,n):(idx,hi,nodes) for p,n,idx,hi,nodes in pool.map(test, jobs)}
    report = []
    for p in points:
        _, hi, work = bounds[p,10]
        _, small, smallwork = bounds[p,9]
        rows = []
        for (n, i), a in signs.items():
            if n != 10:
                continue
            low = primal(a, p, data[p, f"{n}/{i}"]["law"])
            survivors = [law(minor(a,j),p) for j in range(n)]
            rows.append({"idx":i, "lo":str(low), "minor_lo":list(map(str, survivors))})
        minimum = min(Q(row["lo"]) for row in rows)
        deleted = min(Q(x) for row in rows for x in row["minor_lo"])
        assert minimum <= hi
        report.append(dict(p=p, host_low=str(minimum), host_high=str(hi), fresh_high=str(small),
                           any_deletion_low=str(deleted), classes=rows, nodes=[work, smallwork],
                           outside_low=str(Q(15*(p*p-1),p*p)),
                           gap_fresh=str(Q(17,20)*minimum-small),
                           gap_deletion=str(deleted-Q(17,20)*hi)))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidates", type=Path)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    print(json.dumps(main(args.candidates, args.workers), indent=2))
