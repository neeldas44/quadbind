"""Classify the top-ranked pose of every ranking failure as reversed or not.

A ranking failure, for one arm, is an instance where that arm generated a pose
within 2.0 A of the deposited one and ranked a pose beyond 2.0 A first. The
question this answers is what the wrongly ranked pose IS.

Each pose is compared with the deposited ligand by projecting every heavy atom
onto the deposited ligand's long axis and correlating an atom's position along
that axis in the two poses. Near -1 the molecule lies in the same place along
the same line but end for end; near +1 it is the same way round.

Writes flips.tsv, one row per pose-set, so PAPER.md 3.7 and figure 7 are both
checked against a table rather than against memory. The pool columns are what
makes the control possible: a top pose that is reversed means nothing unless
you know how many reversals were there to be chosen.

Run:  python3 flips.py            # writes flips.tsv
      python3 flips.py --check    # derive the 3.7 numbers and print them
      python3 flips.py --self-test
"""
import collections
import csv
import gzip
import io
import os
import sys
from math import comb

import numpy as np

OUT = "flips.tsv"
SUMMARY = "flips_summary.tsv"
CUT = 2.0
FLIP, SAME = -0.8, 0.8
# arm key -> (program, arm) in pose_rmsd.tsv. Only arms whose top-ranked pose
# can be read from their own output format; DOCK 6 and the rescored arms do
# not write a pose file this reads.
ARMS = [("glide_sp", "glide", "sp"), ("glide_xp", "glide", "xp"),
        ("smina", "smina", "vina"), ("rxdock", "rxdock", "default")]


def recs(text):
    # Split on the terminator INCLUDING its newline: a record's title line may
    # be blank, and dropping it shifts the counts line by one.
    return [r for r in text.split("$$$$\n") if r.strip()]


def atoms(rec):
    """(elements, coords) from one V2000 or V3000 record."""
    el, xyz = [], []
    if "M  V30 BEGIN ATOM" in rec:
        block = rec.split("M  V30 BEGIN ATOM")[1].split("M  V30 END ATOM")[0]
        for ln in block.strip().split("\n"):
            f = ln.split()
            if len(f) >= 7 and f[0] == "M":
                el.append(f[3])
                xyz.append([float(f[4]), float(f[5]), float(f[6])])
    else:
        ls = rec.split("\n")
        ci = [i for i, l in enumerate(ls) if l.rstrip().endswith("V2000")]
        if not ci:
            return [], np.zeros((0, 3))
        ci = ci[0]
        n = int(ls[ci][0:3])
        for l in ls[ci + 1:ci + 1 + n]:
            el.append(l[31:34].strip())
            xyz.append([float(l[0:10]), float(l[10:20]), float(l[20:30])])
    return el, np.array(xyz)


def heavy(el, xyz):
    return xyz[np.array([e != "H" for e in el])] if el else xyz


def long_axis(ref):
    """Unit vector along the deposited ligand's longest dimension."""
    c = ref - ref.mean(axis=0)
    return c, np.linalg.svd(c, full_matrices=False)[2][0]


def classify(ref, pose, axis, tref):
    """'flip', 'same' or 'other' for one pose, or None if atoms do not match."""
    if pose.shape != ref.shape:
        return None
    t = (pose - pose.mean(axis=0)) @ axis
    if t.std() == 0 or tref.std() == 0:
        return None
    c = float(np.corrcoef(tref, t)[0, 1])
    return "flip" if c < FLIP else ("same" if c > SAME else "other")


def pose_file(inst, key):
    if key.startswith("glide_"):
        return "glide/dock_%s/%s_lib.sdfgz" % (key.split("_", 1)[1], inst)
    return {"smina": "out/smina/%s.sdf", "rxdock": "out/rxdock/%s.sd"}[key] % inst


def load_poses(path):
    if not os.path.exists(path):
        return []
    if path.endswith(".sdfgz"):
        return recs(gzip.open(path, "rt", encoding="utf-8").read())
    return recs(io.open(path, encoding="utf-8").read())


def build():
    rs = list(csv.DictReader(io.open("pose_rmsd.tsv", encoding="utf-8"), delimiter="\t"))
    out = []
    for key, prog, arm in ARMS:
        for r in rs:
            if r["program"] != prog or r["arm"] != arm:
                continue
            if r["best_rmsd"] in ("", "inf") or r["top1_rmsd"] in ("", "inf"):
                continue
            if not (float(r["best_rmsd"]) <= CUT < float(r["top1_rmsd"])):
                continue
            inst = r["instance"]
            rp = "prep/ref/%s.sdf" % inst
            poses = load_poses(pose_file(inst, key))
            if not poses or not os.path.exists(rp):
                continue
            el, xyz = atoms(recs(io.open(rp, encoding="utf-8").read())[0])
            ref = heavy(el, xyz)
            if len(ref) < 6:
                continue
            c, axis = long_axis(ref)
            tref = c @ axis
            ks = [classify(ref, heavy(*atoms(q)), axis, tref) for q in poses]
            good = [k for k in ks if k]
            if not good or ks[0] is None:
                continue
            out.append({"arm": key, "instance": inst, "top1_class": ks[0],
                        "n_poses": len(good),
                        "n_flip_pool": good.count("flip"),
                        "top1_rmsd": r["top1_rmsd"], "best_rmsd": r["best_rmsd"]})
    cols = ["arm", "instance", "top1_class", "n_poses", "n_flip_pool",
            "top1_rmsd", "best_rmsd"]
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for row in out:
            w.writerow(row)
    write_summary(derive(out))
    return out


def write_summary(d):
    """The derived statistics, so figures.py can label figure 7 from the same
    numbers verify_doc.py checks without taking on a numpy dependency."""
    flat = [("n", d["n"]), ("k", d["k"]),
            ("share_pct", round(100.0 * d["k"] / d["n"])),
            ("pool_pct", round(100 * d["pool"])),
            ("complexes", d["complexes"]),
            ("flipped_instances", d["flipped_instances"]),
            ("flipped_ligands", d["flipped_ligands"]),
            ("flipped_entries", d["flipped_entries"]),
            ("naive_p", "%.4f" % d["naive_p"]),
            ("cluster_p", "%.3f" % d["cluster_p"])]
    for k, (n, f, pool, p) in d["per_arm"].items():
        flat += [("%s_n" % k, n), ("%s_flips" % k, f),
                 ("%s_p" % k, "%.3f" % p)]
    with io.open(SUMMARY, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("key\tvalue\n")
        for a, b in flat:
            fh.write("%s\t%s\n" % (a, b))


def read_summary(path=SUMMARY):
    """stdlib-only reader, for figures.py."""
    d = {}
    for i, ln in enumerate(io.open(path, encoding="utf-8")):
        if i:
            a, b = ln.rstrip("\n").split("\t")
            d[a] = b
    return d


def derive(rows=None):
    """Every number PAPER.md 3.7 states, recomputed from flips.tsv."""
    if rows is None:
        rows = list(csv.DictReader(io.open(OUT, encoding="utf-8"), delimiter="\t"))
    d = {}
    per = collections.OrderedDict()
    for key, _, _ in ARMS:
        rr = [r for r in rows if r["arm"] == key]
        k = sum(1 for r in rr if r["top1_class"] == "flip")
        pool = float(np.mean([int(r["n_flip_pool"]) / float(r["n_poses"]) for r in rr]))
        n = len(rr)
        per[key] = (n, k, pool, exact_ge(k, n, pool))
    d["per_arm"] = per
    d["n"] = sum(v[0] for v in per.values())
    d["k"] = sum(v[1] for v in per.values())
    d["pool"] = float(np.mean([int(r["n_flip_pool"]) / float(r["n_poses"]) for r in rows]))
    d["naive_p"] = exact_ge(d["k"], d["n"], d["pool"])
    d["complexes"] = len({r["instance"] for r in rows})
    flipped = {r["instance"] for r in rows if r["top1_class"] == "flip"}
    d["flipped_instances"] = len(flipped)
    d["flipped_ligands"] = len({i.split("_")[1] for i in flipped})
    d["flipped_entries"] = len({i.split("_")[0] for i in flipped})
    d["cluster_p"] = cluster_p(rows)
    return d


def exact_ge(k, n, p):
    """P(at least k of n) when each is a flip with probability p."""
    return sum(comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1))


def cluster_p(rows, reps=20000, seed=1):
    """The arms dock the same complexes, so resample COMPLEXES, not rows.

    Under the null the ranker is indifferent: each top pose is drawn from its
    own arm's pool. Pooling the rows into one binomial instead treats a complex
    docked by several arms as several independent trials, which it is not.
    """
    by = collections.defaultdict(list)
    for r in rows:
        by[r["instance"]].append((r["top1_class"] == "flip",
                                  int(r["n_flip_pool"]) / float(r["n_poses"])))
    keys = list(by)
    obs = sum(1 for v in by.values() for f, _ in v if f)
    total = sum(len(v) for v in by.values())
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(reps):
        hit = cnt = 0
        for i in rng.integers(0, len(keys), len(keys)):
            for _f, pr in by[keys[i]]:
                hit += rng.random() < pr
                cnt += 1
        if hit * total / float(cnt) >= obs:
            ge += 1
    return ge / float(reps)


def _selftest():
    # a straight rod: reversing it must read as a flip, translating it must not
    ref = np.array([[float(i), 0.0, 0.0] for i in range(8)])
    c, ax = long_axis(ref)
    tref = c @ ax
    assert classify(ref, ref[::-1].copy(), ax, tref) == "flip"
    assert classify(ref, ref + 5.0, ax, tref) == "same"
    assert classify(ref, ref[:4], ax, tref) is None, "atom-count mismatch must be None"
    # exact_ge is a tail: at the base rate it is large, far above it small
    assert 0.3 < exact_ge(3, 10, 0.3) < 1.0
    assert exact_ge(10, 10, 0.3) < 1e-4
    assert abs(exact_ge(0, 5, 0.3) - 1.0) < 1e-12
    # the V2000 reader must find the counts line even with a leading newline
    rec = "\ntitle\n prog\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n" \
          "    1.0000    2.0000    3.0000 C   0  0\n"
    el, xyz = atoms(rec)
    assert el == ["C"] and list(xyz[0]) == [1.0, 2.0, 3.0], (el, xyz)
    print("flips self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest(); raise SystemExit
    _selftest()
    if "--check" in sys.argv:
        d = derive()
        print("  %-10s %5s %6s %8s %9s" % ("arm", "n", "flips", "pool", "p"))
        for k, (n, f, pool, p) in d["per_arm"].items():
            print("  %-10s %5d %6d %7.0f%% %9.3f" % (k, n, f, 100 * pool, p))
        print("  %-10s %5d %6d %7.0f%%" % ("all four", d["n"], d["k"], 100 * d["pool"]))
        print()
        print("  share reversed      %.0f%%" % (100.0 * d["k"] / d["n"]))
        print("  distinct complexes  %d" % d["complexes"])
        print("  reversed by >=1 arm %d instances, %d ligand codes, %d entries"
              % (d["flipped_instances"], d["flipped_ligands"], d["flipped_entries"]))
        print("  pooled binomial     p = %.4f   (invalid: pseudo-replication)" % d["naive_p"])
        print("  cluster resampling  p = %.3f" % d["cluster_p"])
    else:
        rows = build()
        print("wrote %s (%d rows)" % (OUT, len(rows)))
