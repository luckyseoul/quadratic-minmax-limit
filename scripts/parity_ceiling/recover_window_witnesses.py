"""Recover only the missing Boolean vectors in the November 12 receipt.

Use the original seeded generator sequence, solving just the named quotients
at missing rows. Set QOPT to the compiled qopt.c executable. The original
windows.json is an input only. A new output path is required.
"""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
import random

from paley_lib import chi_table, is_prime, paley
from windows import ORB_MAX, exact_max, group_quotients, positive_witness, sampled_groups


def recover(rows):
    if [r["q"] for r in rows] != [q for q in range(5, 1000, 4) if is_prime(q)]:
        raise ValueError("expected the original sequence of 80 primes below 1000")
    rng = random.Random(20261112)
    for row in rows:
        q = row["q"]
        # Draw all generators even on intervening rows to reproduce the
        # state of random.Random. No optimizer is invoked for those rows.
        groups = dict(sampled_groups(q, rng))
        if row["witness_x"] is not None:
            continue
        name = row["L_source"].split()[0]
        C = paley(q)
        for eps, U in group_quotients(C, groups[name], q, chi_table(q)):
            if not 2 <= len(U) <= ORB_MAX or f"{name} ({len(U)} orbits)" != row["L_source"]:
                continue
            for value, x in exact_max(C, U):
                if abs(value) == row["L"]:
                    yield {
                        "q": q, "L": row["L"], "L_source": row["L_source"],
                        "generators": groups[name], "signs": eps, "signed_Q": value,
                        "witness_x": positive_witness(q, C, value, x),
                    }
                    break
            else:
                continue
            break
        else:
            raise ValueError(f"could not reproduce the recorded lower endpoint at q={q}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raw = args.source.read_bytes()
    result = {"windows_sha256": sha256(raw).hexdigest(), "seed": 20261112,
              "rows": list(recover(json.loads(raw)))}
    with args.output.open("x") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
    print("Recovered", [(r["q"], r["signed_Q"]) for r in result["rows"]])


if __name__ == "__main__":
    main()
