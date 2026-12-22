"""Check the finite implications of the stored moment bounds, with no LP search.

Use --replay to recompute the rational bounds as well. Both modes check
all input hashes and the exact recorded output hashes before reading them.
"""
import argparse
from fractions import Fraction as Q
import gzip
from hashlib import sha256
import json
from pathlib import Path
import tempfile

from moment_contact import MASS, check, source, minor, hard, fields, primal
from moment_crossover import main as crossover, law

ROOT = Path("evidence/moment_comparison_20261221")


def verify():
    for name in ("inputs", "boxes", "outputs"):
        for line in (ROOT / (name + ".sha256")).read_text().splitlines():
            digest, path = line.split("  ")
            assert sha256(Path(path).read_bytes()).hexdigest() == digest, path


def records(name, powers, boards, replay):
    rows = {}
    with gzip.open(ROOT / (name + ".jsonl.gz"), "rt") as f:
        for line in f:
            r = json.loads(line)
            key = p, tag = r["p"], r["tag"]
            assert key not in rows and p in powers and tag in boards
            limits = Q(r["lo"]), Q(r["hi"])
            assert 0 < limits[0] <= limits[1]
            if replay:
                assert check(boards[tag], p, r["proof"]) == limits, key
            rows[key] = r
    assert len(rows) == len(boards)*len(powers) == 771
    return rows


def check_seven(rows, boards):
    for p in (16, 32, 64):
        def lo(tag):
            return Q(rows[p, tag]["lo"])

        def hi(tag):
            return Q(rows[p, tag]["hi"])

        hosts = [t for t in boards if t.startswith("7/") and t.count("/") == 1]
        assert sorted(hosts) == ["7/24", "7/28", "7/37", "7/39", "7/41", "7/51"]
        assert all(hard(boards[t]) == 9 for t in hosts)
        best = min(map(hi, hosts))
        # All other classes have hard score at least 11, by parity.
        assert best < 11*Q(p*p-1, p*p)
        possible = [t for t in hosts if lo(t) <= best]
        assert possible
        for tag in possible:
            children = [f"{tag}/{i}" for i in range(7)]
            assert sum(map(lo, children))/7 > Q(11, 14)*hi(tag)
            assert min(map(hi, children)) < Q(11, 14)*lo(tag)
        print(f"n=7, p={p}: mean fails, best succeeds for {', '.join(possible)}")


def check_ten(rows, boards, replay):
    report = json.loads((ROOT / "crossover.json").read_text())
    if replay:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "crossover.jsonl"
            path.write_bytes(gzip.decompress((ROOT / "crossover.jsonl.gz").read_bytes()))
            assert crossover(path, 1) == report
    assert [r["p"] for r in report] == [7, 8, 9]
    assert {t for t in boards if t.startswith("10/") and t.count("/") == 1} == {
        "10/25983", "10/30650"
    }
    for r in report:
        p = r["p"]
        assert all(node[3] == 0 for node in r["nodes"])
        assert {c["idx"] for c in r["classes"]} == {25983, 30650}
        assert Q(r["host_low"]) == min(Q(c["lo"]) for c in r["classes"])
        assert Q(r["any_deletion_low"]) == min(
            Q(x) for c in r["classes"] for x in c["minor_lo"]
        )
        assert Q(r["host_high"]) < Q(r["outside_low"]) == 15*Q(p*p-1, p*p)
        assert Q(r["gap_deletion"]) == Q(r["any_deletion_low"])-Q(17, 20)*Q(r["host_high"]) > 0
        assert Q(r["gap_fresh"]) == Q(17, 20)*Q(r["host_low"])-Q(r["fresh_high"])
        assert (Q(r["gap_fresh"]) > 0) == (p in (7, 8))
    # The first two upper caps apply to each orientation separately because
    # no box exhausted the subdivision budget above its target. The p=8
    # lower laws below remain feasible even at epsilon=1/49.
    for c in report[1]["classes"]:
        tag = f'10/{c["idx"]}'
        a = boards[tag]
        atoms = rows[8, tag]["proof"]["law"]
        assert hard(a) == 13
        assert min(sum(m for m, s, _ in atoms if s == sign)
                   for sign in (-1, 1))*49 >= MASS
        assert primal(a, 8, atoms) == Q(c["lo"])
        assert len(c["minor_lo"]) == 10
        for i, value in enumerate(c["minor_lo"]):
            b = boards[f"{tag}/{i}"]
            target = 2*hard(b)
            counts = [sum(sum(fields(b, x, sign)) == target for x in range(1 << 8))
                      for sign in (-1, 1)]
            # Each winning atom has mass at least the integer quotient.
            assert 49*min(counts)*(MASS//sum(counts)) >= MASS
            assert law(b, 8) == Q(value)
    low = Q(report[1]["host_low"])
    deleted = Q(report[1]["any_deletion_low"])
    assert low > Q("14.39695") and deleted > Q("12.81221")
    assert Q("14.65") < 15*Q(48, 49)
    assert Q("12.25")**2 < Q(9, 10)**3 * low**2
    assert Q(9, 10)**3 * Q("14.65")**2 < deleted**2
    print("n=10, 7 <= p <= 8, 0 <= epsilon <= 1/49: normalized comparison certified")
    print("n=10, p=7,8,9, epsilon=1/p^2: tangent witnesses checked (p=9 fresh inconclusive)")


def main(replay):
    verify()
    boards = {"3/0": [[0, 1, 1], [1, 0, 1], [1, 1, 0]]}
    for n, idx, _, a in source():
        tag = f"{n}/{idx}"
        assert tag not in boards
        boards[tag] = a
        for i in range(n):
            boards[f"{tag}/{i}"] = minor(a, i)
    check_seven(records("candidates", (16, 32, 64), boards, replay), boards)
    check_ten(records("crossover", (7, 8, 9), boards, replay), boards, replay)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("The certificate checks require enabled assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true", help="recompute the rational enclosures")
    main(parser.parse_args().replay)
