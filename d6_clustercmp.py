"""Compare DOCK 6 pose sets docked at two cluster_rmsd_threshold values.

The pairing is exact: each instance was prepared once and docked twice against
the identical surface, spheres and grid, so the only difference between a pair
is the parameter. That makes the two-sided exact binomial on discordant pairs
the right test -- the same one used for every arm comparison in this study.

  python3 d6_clustercmp.py <sweep-root> [--self-test]
"""
import math
import os
import subprocess
import sys

CUT = 2.0                      # this study's hit cutoff
THRESHOLDS = ("1.0", "2.0")


def binom_two_sided(k, n):
    """P(as or more extreme than k of n) under p=0.5, both tails."""
    if n == 0:
        return 1.0
    c = [math.comb(n, i) for i in range(n + 1)]
    tot = float(sum(c))
    target = c[k]
    # Sum every outcome no more likely than the observed one: that is what
    # makes it two-sided without doubling, which is wrong for odd n.
    return sum(c[i] for i in range(n + 1) if c[i] <= target) / tot


def rmsds(ref, poses):
    if not (os.path.exists(ref) and os.path.exists(poses)
            and os.path.getsize(poses) > 0):
        return []
    p = subprocess.run(["obrms", "-f", ref, poses], capture_output=True,
                       text=True)
    out = []
    for line in p.stdout.splitlines():
        f = line.split()
        if len(f) >= 3 and f[0] == "RMSD":
            try:
                v = float(f[2])
            except ValueError:
                continue
            if v == v and v != float("inf"):   # drop nan and inf
                out.append(v)
    return out


def main(root, q):
    rows = []
    for inst in sorted(os.listdir(root)):
        d = os.path.join(root, inst)
        if not os.path.isdir(d):
            continue
        ref = os.path.join(q, "prep", "ref", inst + ".sdf")
        vals = {}
        for t in THRESHOLDS:
            v = rmsds(ref, os.path.join(d, "poses_%s.mol2" % t))
            if not v:
                vals = None
                break
            vals[t] = (v[0], min(v))
        if vals:
            rows.append((inst, vals))

    if not rows:
        print("no paired instances found in %s" % root)
        return 1

    print("paired instances: %d\n" % len(rows))
    hdr = "%-20s %18s %18s" % ("instance", "thr=1.0 t1/best", "thr=2.0 t1/best")
    print(hdr)
    print("-" * len(hdr))
    for inst, v in rows:
        print("%-20s %8.2f %8.2f %8.2f %8.2f"
              % (inst, v["1.0"][0], v["1.0"][1], v["2.0"][0], v["2.0"][1]))

    print()
    for idx, what in ((0, "top-1"), (1, "best-of-10")):
        a = sum(1 for _, v in rows if v["1.0"][idx] <= CUT)
        b = sum(1 for _, v in rows if v["2.0"][idx] <= CUT)
        disc = [(v["1.0"][idx] <= CUT, v["2.0"][idx] <= CUT) for _, v in rows
                if (v["1.0"][idx] <= CUT) != (v["2.0"][idx] <= CUT)]
        k = sum(1 for x, _ in disc if x)
        p = binom_two_sided(k, len(disc))
        print("%-11s hits: thr1.0 %d, thr2.0 %d of %d  "
              "discordant %d (%d:%d)  p=%.3f"
              % (what, a, b, len(rows), len(disc), k, len(disc) - k, p))
        # Hit counts can tie while the distances move a lot, so report the
        # distances too -- that is where a 3.15-to-13.08 shift shows up.
        m1 = sum(v["1.0"][idx] for _, v in rows) / len(rows)
        m2 = sum(v["2.0"][idx] for _, v in rows) / len(rows)
        better = sum(1 for _, v in rows if v["2.0"][idx] < v["1.0"][idx] - 0.01)
        worse = sum(1 for _, v in rows if v["2.0"][idx] > v["1.0"][idx] + 0.01)
        print("%-11s mean RMSD: thr1.0 %.2f, thr2.0 %.2f   "
              "thr2.0 closer on %d, further on %d, tied on %d"
              % ("", m1, m2, better, worse, len(rows) - better - worse))
    return 0


def self_test():
    assert abs(binom_two_sided(0, 0) - 1.0) < 1e-12
    # 0 of 5 one way: both tails are the two single-outcome ends, 2/32.
    assert abs(binom_two_sided(0, 5) - 2.0 / 32) < 1e-12
    assert abs(binom_two_sided(5, 5) - 2.0 / 32) < 1e-12
    # Even n, dead centre: every outcome is at least as likely, so p=1.
    assert abs(binom_two_sided(2, 4) - 1.0) < 1e-12
    # Odd n, the two central outcomes tie, so p must still be 1.
    assert abs(binom_two_sided(2, 5) - 1.0) < 1e-12
    print("self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        self_test()
    else:
        sys.exit(main(sys.argv[1], os.environ.get("QUADBIND", ".")))
