"""Extract specific previously scored signings. No family optimization."""
import json
from pathlib import Path
import tarfile

import numpy as np

from deletion_game_common import as_masks, as_matrix
from paley_structural_lift_family import lift, paley_conference


def bank():
    folder = Path("evidence/original_mo_broad_campaign_20260906")
    scores = [27, 30, 32, 33, 39, 40, 44, 49, 53, 56, 60, 61, 67, 70, 72, 75, 79, 80]
    boards = {}
    for path in ("K15_exact_minimizer_20260911", "m16_phi30_witness_20260911",
                 "m19_phi39_witness_20260911"):
        item = json.loads(Path(f"evidence/{path}.json").read_text())
        boards[len(item["A"])] = item["A"]
    # Recreate only the single stored q=9, order-20 witness (Phi=40).
    boards[20] = lift(paley_conference(9))
    with tarfile.open(folder / "cpu_campaign.tar.gz") as ar:
        for member in ar:
            for n in (17, 18, 21, 22, 23, 24, 25, 26):
                if member.name.endswith(f"/final_winners/best_n{n}.txt"):
                    rows = ar.extractfile(member).read().splitlines()
                    assert int(rows[0]) == n and n not in boards
                    boards[n] = [list(map(int, row.split())) for row in rows[1:]]
    with tarfile.open(folder / "nuka_campaign.tar.gz") as ar:
        for member in ar:
            for n in range(27, 33):
                case = "odd-principals" if n % 2 else ("seeded" if n == 30 else "seeded-v3")
                if member.name.endswith(f"/mo-nuka-20260906-{case}/best_n{n}.json"):
                    item = json.load(ar.extractfile(member))
                    assert item["Phi"] == scores[n-15] and n not in boards
                    boards[n] = item["A"]
    for n, value in enumerate(scores, 15):
        a = as_masks(boards[n])
        assert len(a) == n and np.array_equal(as_matrix(a), boards[n])
        yield n, value, a


if __name__ == "__main__":
    for n, value, a in bank():
        print(n, value, *a)
