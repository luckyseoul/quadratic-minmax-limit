"""Verify retained game evidence and calculate aggregate laws and paired errors.

Run with the evidence directory as the sole positional argument. The
full GPU microdata are optional unless --micro is passed. All other
tables are recomputed from the public, compressed records.
"""

from argparse import ArgumentParser
from collections import defaultdict
import gzip
from hashlib import sha256
import json
from math import comb, sqrt
from pathlib import Path

import numpy as np


def digest(x):
    return sha256(x).hexdigest()


def read_json(p):
    return json.loads(p.read_text())


def check(manifest, get):
    for entry in manifest.read_text().splitlines():
        val, f = entry.split()
        assert val == digest(get(Path(f))), f


def mean_se(x):
    x = np.asarray(x, dtype=float)
    assert x.ndim == 1 and len(x) > 1
    return [round(float(np.mean(x)), 8), round(float(np.std(x, ddof=1)/sqrt(len(x))), 8)]


def summarize(scores):
    return {k: mean_se(v) for k, v in scores.items()}


def choose(z, cost):
    c = np.asarray(cost)
    keep = c == c.min(axis=-1, keepdims=True)
    return (z*keep).sum(axis=-1)/keep.sum(axis=-1)


def histogram(samples):
    v, c = np.unique(samples, return_counts=True)
    return {str(int(k)): int(t) for k, t in zip(v, c, strict=True)}


def load_matched(p):
    raw = gzip.decompress((p/"matched.txt.gz").read_bytes())
    assert digest(raw) == (p/"runs/rescore.inputs").read_text().splitlines()[-1].split()[0]
    sample = np.zeros((8, 4096, 4, 3), dtype=int)
    masks, prefix, fresh = {}, [], []
    for j, line in enumerate(raw.splitlines(keepends=True)):
        n, r, t, seed, steps, batch, a, b, first, last, *bits = map(int, line.split())
        assert (n, t, r) == (15+j//16384, j//4%4096, (0, 1, 4, 8)[j % 4])
        assert len(bits) == n and seed == 21000000+n*10000+t
        assert 0 <= first < steps and steps*batch == 3072 and b <= min(a, last)
        sample[n-15, t, j % 4] = a, b, first
        if r in (0, 1) and t < 1536:
            masks[n, t, r] = b
            fresh.append(line)
            if t < 1024:
                prefix.append(line)
    assert j == 131071 and np.all(sample[:, :, :, 0] == sample[:, :, :1, 0])
    assert digest(b"".join(prefix)) == (p/"runs/panel1.inputs").read_text().splitlines()[-1].split()[0]
    assert digest(b"".join(fresh)) == (p/"runs/fresh.inputs").read_text().splitlines()[-2].split()[0]
    assert digest(b"".join(x for x in fresh if int(x.split()[2]) >= 1024)) == (
        p/"runs/shells.inputs").read_text().splitlines()[-1].split()[0]
    records = {}
    for n, s in enumerate(sample, 15):
        v = s[:, :, 1]
        z = v[:, 0]-v[:, 1]
        records[n] = dict(score_histograms=[histogram(col) for col in v.T],
                          mean_scores=v.mean(axis=0).tolist(), best=int(v.min()),
                          hits=(v == v.min()).sum(axis=0).tolist(),
                          benefit_of_low_noise=mean_se(z),
                          losses_ties_wins=[int((z < 0).sum()), int((z == 0).sum()), int((z > 0).sum())])
    return records, masks


def panel(p, masks, followup):
    shell = defaultdict(list)
    if followup:
        raw = gzip.decompress((p/"panel/shells.txt.gz").read_bytes())
        logs = {r["name"]: r["output"] for r in read_json(p/"runs/log.json")["runs"]}
        for host, data in (("jellyfin", raw.splitlines(keepends=True)[:6144]),
                           ("nuka", raw.splitlines(keepends=True)[6144:])):
            assert digest(b"".join(data))+"  "+host+".txt" in logs["shells_"+host]
        for line in raw.splitlines():
            n, t, r, *vec = map(int, line.split())
            assert (t, r) == (1024+len(shell[n])//2, len(shell[n])%2)
            shell[n].append(vec)
    name = "fresh" if followup else "panel"
    start, end = (1024, 1536) if followup else (0, 1024)
    result = {}
    for n in range(15, 23):
        with np.load(p/f"panel/{name}_{n}.npz") as f:
            b = dict(f)
        assert b["record"].tolist() == [masks[n, t, r] for t in range(start, end) for r in (0, 1)]
        z = b["test"]/1024
        assert z.shape == ((end-start)*2, n)
        label = b["trained"].argmin(axis=1)
        assert np.array_equal(label, b["label"])
        fixed = z[np.arange(len(label)), label]
        average = z.mean(axis=1)
        score = b["score"]/1024
        least = b["least_sum"]/(1024*n)
        edited = b["edited"]/1024
        active = b["move"] != 0
        assert np.all((edited == fixed) | active) and np.max(abs(edited-fixed)) <= 2
        assert np.all(average <= least) and np.all(least <= 2*score/n+1e-12)
        target = 1.5*score/n
        stats = dict(target=target, random=average, clean=choose(z, b["clean"]),
                     cycles=choose(z, b["cycles"]), one=choose(z, b["one"]),
                     trained_uniform=choose(z, b["trained"]), trained=fixed,
                     edited=edited, adaptive=b["adaptive"]/1024,
                     tie_recovery=2*score/n-least, additional_recovery=least-average,
                     edit_gain=edited-fixed, edit_margin=edited-target,
                     deficit_positive=b["positive"]/(1024*n), edit_rate=active.astype(int))
        if followup:
            costs = np.asarray(shell[n], dtype=np.int64).reshape(len(z), n, 4)
            assert np.array_equal(costs[:, :, 0], b["record"][:, None]+b["clean"])
            one = 63*costs[:, :, 0]+costs[:, :, 1]
            assert np.array_equal(one, b["one"])
            two = 63*one+costs[:, :, 2]
            three = 63*two+costs[:, :, 3]
            stats["two"], stats["three"] = choose(z, two), choose(z, three)
            for k, c in (("clean", b["clean"]), ("one", one), ("two", two), ("three", three)):
                stats[k+"_labels"] = (c == c.min(axis=1, keepdims=True)).sum(axis=1)
            base = costs[:, :, 0]
            stats["all_min_saturated"] = np.all((base != base.min(axis=1, keepdims=True)) |
                        (costs[:, :, 1] == comb(n-1, 2)*(base+2)), axis=1)
            stats["pair_gain"] = stats["two"]-stats["one"]
            stats["third_gain"] = stats["three"]-stats["two"]
            stats["three_minus_trained"] = stats["three"]-stats["trained_uniform"]
            stats["three_minus_fixed"] = stats["three"]-fixed
            stats["three_margin"] = stats["three"]-target
        stats["one_minus_trained"] = stats["one"]-stats["trained_uniform"]
        result[n] = [summarize({k: x[r::2] for k, x in stats.items()}) for r in (0, 1)]
    return result


def large(p):
    bank = {}
    for line in (p/"large/bank.txt").read_text().splitlines():
        n, value, *bits = map(int, line.split())
        assert len(bits) == n and n not in bank
        bank[n] = value
    assert sorted(bank) == list(range(15, 33))
    boards = {}
    sizes = dict(train=0, test=0, move_values=0, spin_pairs=0)
    for n in range(15, 33):
        k = 1+comb(n-1, 2)
        for rate in (1, 4):
            key = f"n{n}-r{rate}"
            a, b, c = gzip.decompress((p/f"large/{key}.train.gz").read_bytes()).splitlines()
            clean, cost = (np.array(line.split(), dtype=np.int64).reshape(n, k) for line in (a, b))
            train, test, i, seq, joint = map(int, c.split())
            assert test == 3*train and np.max(clean[:, 0]) <= bank[n]
            assert i == int(np.argmin(cost[:, 0]))
            assert seq == i*k+int(np.argmin(cost[i])) and joint == int(np.argmin(cost))
            assert np.max(abs(cost-cost[:, :1])) <= 2*train
            assert np.max(abs(clean-clean[:, :1])) <= 2
            assert np.all((clean-clean[:, :1])%2 == 0)
            x = np.loadtxt(p/f"large/{key}.test.gz", dtype=np.int32)
            assert x.shape == (test, 6+3*n)
            z, h, d = np.split(x[:, 4:-2], 3, axis=1)
            assert np.all((0 <= d) & (d <= z) & (z <= h))
            assert np.array_equal(d == 0, z == h)
            assert np.all(x[:, 1] > 0) and np.all(x[:, 2] < n)
            for ed, col in ((seq, -2), (joint, -1)):
                diff = x[:, col]-z[:, ed//k]
                assert np.max(abs(diff)) <= 2 and np.all(diff % 2 == 0)
                if ed % k == 0:
                    assert not diff.any()
            target = 1.5*x[:, 0]/n
            tie = 2*x[:, 0]/n-h.mean(axis=1)
            assert (tie >= -1e-10).all()
            scores = dict(target=target, random=z.mean(axis=1), trained=z[:, i],
                          seq=x[:, -2], joint=x[:, -1], adaptive=z.max(axis=1),
                          tie_recovery=tie, additional_recovery=(h-z).mean(axis=1),
                          any_other_orientation=x[:, 3], positive=(d > 0).mean(axis=1),
                          joint_margin=x[:, -1]-target, joint_gain=x[:, -1]-z[:, i])
            boards[key] = dict(clean=bank[n], train=train, test=test, label=i,
                               seq=divmod(seq, k), joint=divmod(joint, k),
                               score_histogram=histogram(x[:, 0]), uniform_vertex_histogram=histogram(z),
                               chosen_histogram=histogram(x[:, -1]), statistics=summarize(scores))
            sizes["train"] += train
            sizes["test"] += test
            sizes["move_values"] += n*k*train
            sizes["spin_pairs"] += (train+test)*(1 << (n-1))
    return dict(totals=sizes, orders=boards)


def pilot_stats(p):
    result = {}
    for n in range(11, 23):
        for rate in (1, 4, 8):
            key = f"n{n}-r{rate}"
            desc = read_json(p/f"scoring/{key}.json")
            with np.load(p/f"scoring/{key}.npz") as f:
                b = dict(f)
            assert b["score"].size == desc["trials"]
            score = b["score"].astype(int)
            z, h = b["saved"].astype(int), b["least"].astype(int)
            label = desc["label"]
            assert label == int(np.argmin(desc["cost"]["trained"]))
            assert desc["chosen_steps"] == int(np.argmin(desc["repair_sums"]))
            assert np.all(z <= h) and np.array_equal(b["deficit"] == 0, z == h)
            assert np.array_equal(b["fields"].sum(axis=1), 2*score*b["count"])
            assert np.all(b["fields"] >= h*b["count"][:, None])
            baseline = b["control_score"].astype(int)
            ref = b["control_saved"].astype(int)
            assert np.array_equal(b["control_deficit"] == 0, ref == b["control_least"])
            metrics = {k: choose(z, desc["cost"][k]) for k in ("clean", "cycles", "one")}
            metrics.update(target=1.5*score/n, random=z.mean(axis=1), trained=z[:, label],
                           adaptive=z.max(axis=1), edited=b["repaired"],
                           edit_gain=b["repaired"]-z[:, label], edit_margin=b["repaired"]-1.5*score/n,
                           tie_recovery=2*score/n-h.mean(axis=1), additional_recovery=(h-z).mean(axis=1),
                           control_target=1.5*baseline/n, control_random=ref.mean(axis=1),
                           control_tie_recovery=2*baseline/n-b["control_least"].mean(axis=1))
            if n > 11:
                metrics["previous"] = b["alternative"]
            result[key] = dict(n=n, q64=rate, test=len(score), seed=desc["seed"],
                               edits=desc["chosen_steps"], statistics=summarize(metrics),
                               score_histogram=histogram(score), saved_histogram=histogram(z),
                               trained_histogram=histogram(z[:, label]),
                               control_score_histogram=histogram(baseline))
    return result


def main():
    ap = ArgumentParser()
    ap.add_argument("evidence", type=Path)
    ap.add_argument("--micro", action="store_true", help="also read local GPU microdata")
    ap.add_argument("--out", type=Path, help="new directory to create, else compare stored summaries")
    args = ap.parse_args()
    p = args.evidence
    if args.out:
        args.out.mkdir(exist_ok=False)
    for name, sub in (("exact", "exact"), ("fresh", "panel"), ("panel1", "panel")):
        check(p/f"runs/{name}.outputs", lambda f: (p/sub/f.name).read_bytes())
    check(p/"runs/large.outputs", lambda f: gzip.decompress((p/"large"/(f.name+".gz")).read_bytes()))
    matched, masks = load_matched(p)
    items = dict(matched=matched, panel=panel(p, masks, False), fresh=panel(p, masks, True),
                 large=large(p))
    if args.micro:
        check(p/"runs/scoring.outputs", lambda f: (p/"scoring"/f.name).read_bytes())
        items["pilot"] = pilot_stats(p)
    for k, item in items.items():
        text = json.dumps(item, indent=1, sort_keys=True)+"\n"
        if args.out:
            with (args.out/f"{k}.json").open("x") as f:
                f.write(text)
        else:
            assert read_json(p/f"summary/{k}.json") == json.loads(text)
        print(k, digest(text.encode()), flush=True)


if __name__ == "__main__":
    main()
