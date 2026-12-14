"""Finite table diagnostics and explicitly requested heuristic candidate estimates."""

from __future__ import annotations

import argparse
import csv
from dataclasses import asdict
import time

from experiment.analysis import exact_series, test_h1_predictions
from experiment.constructive import local_search_candidate, residue_pattern_candidate
from experiment.exact import verify_against_oeis
from experiment.output import new_run_directory, write_new_json


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--max-exact", type=int, default=0,
                   help="Opt-in exhaustive table verification through n<=7; 0 skips.")
    p.add_argument("--constructive-ns", default="",
                   help="Opt-in comma-separated orders for heuristic candidate search.")
    p.add_argument("--skip-constructive", action="store_true")
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--n-outer", type=int, default=120)
    p.add_argument("--output-dir", help="A new, nonexistent directory; default runs/<fresh>.")
    args = p.parse_args(argv)
    if not 0 <= args.max_exact <= 7 or args.n_outer < 0:
        p.error("max-exact must be 0..7 and n-outer nonnegative")
    try:
        orders = [int(x.strip()) for x in args.constructive_ns.split(",") if x.strip()]
    except ValueError:
        p.error("constructive-ns must contain integer orders")
    if any(n < 2 for n in orders):
        p.error("candidate orders must be at least two")

    output = new_run_directory(args.output_dir, label="experiment1-python")
    start = time.monotonic()
    verified = verify_against_oeis(range(1, args.max_exact+1))
    if not all(row["match"] for row in verified.values()):
        raise RuntimeError("exact table verification failed")
    exact_rows, estimates = exact_series(15), []
    if not args.skip_constructive:
        for n in orders:
            candidates = []
            residue = residue_pattern_candidate(n, seed=args.seed)
            if residue is not None:
                candidates.append(residue)
            candidates.append(local_search_candidate(n, seed=args.seed+n,
                                                     n_outer=args.n_outer))
            chosen = min(candidates, key=lambda c: c.estimated_phi)
            row = asdict(chosen)
            row["all_candidates"] = [asdict(c) for c in candidates]
            estimates.append(row)
    payload = {
        "schema": "finite_heuristic_diagnostic_v2",
        "source": "Python heuristic runner; distinct from historical PowerShell H1",
        "exact_verification": verified,
        "exact_series": exact_rows,
        "candidate_estimates": estimates,
        "finite_predictions": test_h1_predictions(exact_rows, estimates),
        "elapsed_seconds": time.monotonic()-start,
        "claims": {
            "candidate_norms_certified": False,
            "half_is_finite_upper_bound": False,
            "convergence_proved": False,
        },
        "limitations": [
            "Greedy spin scores are lower estimates of each retained matrix's norm.",
            "They provide neither an upper nor a lower bound on the minimum m_n.",
            "One half is an asymptotic reference; the exact prefix is finite data.",
        ],
    }
    write_new_json(output/"experiment1-python.json", payload)
    with (output/"experiment1-python-series.csv").open("x", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["n", "F_exact", "candidate_phi_estimate", "normalized_value", "source"])
        for row in exact_rows:
            writer.writerow([row["n"], row["F"], "", row["L_n"], "stored_exact_table"])
        for row in estimates:
            writer.writerow([row["n"], "", row["estimated_phi"], row["normalized_estimate"],
                             "uncertified_candidate_score"])
    print(output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
