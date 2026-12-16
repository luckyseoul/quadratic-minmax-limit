"""Compare the two-round policies using one equal weight per stored order.

Read only the public reports and the exact control. Estimates for a given
cell are paired within each prefix, as in deletion_game_preview_report.py.
"""
import argparse
from fractions import Fraction as F
import json
from math import sqrt
from pathlib import Path
from statistics import fmean


def pooled(rows, key):
    """Standard error for the mean on this fixed panel, conditional on training."""
    pairs = [x["statistics"][key] for x in rows]
    return [round(fmean(z for z, _ in pairs), 7),
            round(sqrt(sum(se**2 for _, se in pairs))/len(rows), 7)]


def summarize(data, exact):
    nboards = range(15, 33)
    result = dict(early={}, half={}, control={}, counts={}, convergence_proved=False)
    assert len(data) == 4*(len(nboards)+1)
    assert len(exact) == 35 and sum(len(x["points"]) for x in exact) == 210
    prefixes = games = pairs = 0
    for name, x in data.items():
        n, r, div = [int(a[1:]) for a in name.split("-")]
        a, b = F(x["a"]), F(x["b"])
        assert n in [10, *nboards] and div in [n, 2] and r in (1, 4)
        assert a == F(r, 64*div) and a+b-2*a*b == F(r, 64)
        st = x["statistics"]
        assert st["upper"][0] <= st["hindsight"][0]
        prefixes += x["prefixes"]
        draws = x["prefixes"]*x["draws"]
        games += draws
        pairs += draws*(1 << (n-1))
    result["counts"] = dict(prefixes=prefixes, games=games, projective_pairs=pairs)
    for r in [1, 4]:
        q = F(r, 64)
        control, = [x for x in exact if x["n"] == 10 and F(x["q"]) == q]
        result["control"][str(q)] = {}
        for mode in ["early", "half"]:
            rows = [data[f"n{n}-r{r}-d{n if mode == 'early' else 2}"] for n in nboards]
            part = {}
            for key in ["early_gain", "trained_gain", "upper_gain", "predicted_gain",
                        "hindsight_gain", "training_difference", "change"]:
                part[key] = pooled(rows, key)
            part["positive_margin_orders"] = {}
            for key in ["fixed", "early", "trained", "upper", "capped"]:
                part["positive_margin_orders"][key] = [
                    n for n, x in zip(nboards, rows, strict=True)
                    if x["statistics"][key+"_margin"][0] > 0]
            part["positive_price_gain"] = sum(x["statistics"]["early_gain"][0] > 0
                                               for x in rows)
            part["mean_absolute_prediction_error"] = round(fmean(
                abs(x["statistics"]["early_gain"][0]-x["statistics"]["predicted_gain"][0])
                for x in rows), 7)
            part["mean_shared_fraction"] = round(fmean(x["shared_variance"]/x["variance"]
                                                       for x in rows), 7)
            result[mode][str(q)] = part
            div = 10 if mode == "early" else 2
            sim = data[f"n10-r{r}-d{div}"]
            match, = [x for x in control["points"] if F(x["a"]) == q/div]
            gain = F(match["saving"])-F(control["points"][0]["saving"])
            stats = sim["statistics"]
            result["control"][str(q)][mode] = dict(
                optimum_gain=round(float(gain), 9), price_gain=stats["early_gain"],
                trained_gain=stats["trained_gain"], upper_gain=stats["upper_gain"])
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("folder", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    def read(name):
        return json.loads((args.folder/(name+".json")).read_text())
    gpu, cpu = read("gpu"), read("cpu")
    assert not (gpu.keys() & cpu.keys()) and len(gpu) == 20 and len(cpu) == 56
    out = summarize(gpu | cpu, read("exact"))
    with args.output.open("x") as f:
        f.write(json.dumps(out, indent=2, sort_keys=True)+"\n")
