"""Bound the marked-row gain by integration against exact integer counts."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import flint
from flint import arb
import numpy as np

from marked_row_minima import bounds, parameters, scalar, RATES, fixed, SCALE

COUNTS = "2d12bdd52bdcee71d94e7337f0e7e5071111ca825ec99a4fc60322d906e78c1e"
MINIMA = "5c988c5ea10e063f63f5c6c71f7dcda85eb6c953f1a9a6186a5134d4a248f6ee"


def read_hist(path):
    assert sha256(path.read_bytes()).hexdigest() == COUNTS
    with np.load(path) as f:
        data = dict(f)
    assert data["mult"].tolist() == [5, 5]
    labels = [tuple(map(int, row)) for row in data["labels"]]
    where = {r: i for i, r in enumerate(labels)}
    reverse = [where[r[4:]+r[:4]] for r in labels]
    a, b = data["hist"]
    assert np.array_equal(a, b[:, :, reverse])
    return a, labels


def read_minima(path):
    assert sha256(path.read_bytes()).hexdigest() == MINIMA
    m = json.loads(path.read_text())
    return {(r["n"], r["den"], r["modified"]):
            arb(r["minimum"], m["radius"])/m["scale"] for r in m["minima"]}


def mass(n, amplitude):
    # Per labelled configuration, without a binomial coefficient.
    if (amplitude-1).is_zero():
        return [arb(1)] + [arb(0)]*n
    q = (1-1/amplitude)/2
    return [q**i*(1-q)**(n-i) for i in range(n+1)]


def probabilities(hist, a, c):
    vals = [fixed(x*y) for x in mass(36, a) for y in mass(9, c)]
    mat = hist.reshape(370, -1).astype(object)
    counts = mat.sum(axis=0)
    # Round each pattern probability with error < 1/SCALE. Apply the
    # integer table, then include all errors, including at the endpoints.
    ns = np.array(vals, dtype=object) @ mat
    p = [arb(int(num), int(cnt))/SCALE for num, cnt in zip(ns, counts)]
    assert sum(p).contains(1) and sum(counts) == 2**45
    return p


def best(plus, minus, z):
    mid = (plus+minus)/2
    delta = (plus-minus)/2
    cost = scalar(delta, z)[0]
    return mid + abs(delta) + cost


def payoff(label, a, c, z):
    p, e, y, f, m, h, w, g = label
    survive = best(a*p, a*m, z)
    if z.is_zero() and p == m:
        keep = c*max(e, h)
    else:
        p_plus = scalar(a*(p-m)/2, z)[1]
        keep = c*(p_plus*e+(1-p_plus)*h)
    choose = best(a*p+c*e, a*m+c*h, z)
    extended = best(a*y+c*f, a*w+c*g, z)
    return (survive, keep, choose-survive-keep, extended-choose, extended)


def average(prob, labels, a, c, z):
    assert (a-c).contains(0) or a > c
    assert 5*a < 7*c
    vals = [payoff(r, a, c, z) for r in labels]
    for row in vals:
        assert all(x > arb("-1e-40") for x in row)
    return [sum(x*y for x, y in zip(prob, col)) for col in zip(*vals)]


def game(hist, labels, minima, den, modified, steps):
    # Move theta of the row variance. For the original game start with
    # exactly the scalar needed for this move, deduct its full expected cost.
    b, v = parameters(den)
    n, m = 10, 9
    jn = minima[n, den, modified]
    jm = minima[m, den, modified]
    p0 = probabilities(hist, b, b)
    values = []
    for step in range(steps+1):
        theta = arb(step)/steps
        a = (1+v*(1+theta/(m-1))).sqrt()
        c = (1+v*(1-theta)).sqrt()
        lam = a/b
        moved = theta*v*m/2
        z = v*comb(n, 2) if modified else moved
        end = z-moved if modified else arb(0)
        cost = arb(0) if modified else average(p0, labels, b, b, z)[-1]-jn
        prob = probabilities(hist, a, c)
        survive, keep, change_sign, change_spin, extended = average(prob, labels, a, c, end)
        gain = extended-survive
        credit = survive-lam*jm
        goal = (3-theta*v/(1+v))*jn/(2*n)
        exact_goal = (1-lam*(arb(m)/n)**arb("1.5"))*jn
        shift = extended-jn-cost
        assert credit > arb("-1e-10") and cost > arb("-1e-10")
        if not step:
            assert shift.contains(0)
        row = {
            "theta": step, "target": goal, "finite_target": exact_goal,
            "survive": survive, "keep": keep, "change_sign": change_sign,
            "change_spin": change_spin, "gain": gain, "surplus": credit,
            "scalar_cost": cost, "endpoint_minus_initial": shift,
            "field_margin": gain-goal-cost, "credited_margin": gain+credit-goal-cost,
            "finite_margin": gain+credit-exact_goal-cost,
        }
        report = {k: bounds(x/100) for k, x in row.items() if k != "theta"}
        values.append({"step": step, **report})
    return {"den": den, "modified": modified, "steps": steps, "values": values}


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("counts", type=Path)
    ap.add_argument("minima", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    flint.ctx.prec = 256
    hist, labels = read_hist(args.counts)
    minima = read_minima(args.minima)
    games = []
    for d in RATES:
        for modified in (False, True):
            result = game(hist, labels, minima, d, modified, 8)
            for k in (0, 4, 8):
                r = result["values"][k]
                print(d, modified, k, *(round(r[x]/1e10, 7) for x in (
                    "keep", "change_sign", "change_spin", "gain", "surplus",
                    "target", "scalar_cost", "endpoint_minus_initial", "field_margin",
                    "credited_margin", "finite_margin")), flush=True)
            games.append(result)
    with args.out.open("x") as f:
        json.dump({"games": games, "scale": 10**10, "radius": 1},
                  f, indent=2, sort_keys=True)
        f.write("\n")
