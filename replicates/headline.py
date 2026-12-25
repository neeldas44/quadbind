"""Per-pass Smina headline, straight off the three scored tables.

The question this answers is narrow: if the paper prints one number per arm,
which number is it, and what does it vary by. Counts first, percentages
derived -- a percentage quoted without its numerator hides that one flipped
instance is worth half a point here.
"""
import csv, sys

PASSES = [("replicate 1", "pose_rmsd.rep1.tsv"),
          ("replicate 2", "pose_rmsd.rep2.tsv"),
          ("pass 3",      "pose_rmsd.rep3.tsv")]
S = "replicates/"
ARMS = ["vina", "vinardo", "vina_tight", "vinardo_tight"]

def load(p):
    got = {}
    with open(S + p, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["arm"] in ARMS:
                got.setdefault(r["arm"], {})[r["instance"]] = (
                    r["hit_top1"] in ("1", "True", "yes"),
                    r["hit_best"] in ("1", "True", "yes"))
    return got

tables = [(name, load(p)) for name, p in PASSES]

print("%-16s %-12s %5s  %-22s %-22s" % ("arm", "pass", "n", "top-1", "best-of-10"))
summary = {}
for arm in ARMS:
    t1s, bns, ns = [], [], []
    for name, g in tables:
        rows = g[arm]
        n = len(rows)
        t1 = sum(1 for v in rows.values() if v[0])
        bn = sum(1 for v in rows.values() if v[1])
        ns.append(n); t1s.append(t1); bns.append(bn)
        print("%-16s %-12s %5d  %3d  = %5.1f%%          %3d  = %5.1f%%" %
              (arm, name, n, t1, 100.0 * t1 / n, bn, 100.0 * bn / n))
    assert len(set(ns)) == 1, (arm, ns)
    n = ns[0]
    summary[arm] = (n, t1s, bns)
    print("%-16s %-12s %5d  %3d-%-3d = %4.1f-%4.1f%%     %3d-%-3d = %4.1f-%4.1f%%" %
          ("", "RANGE", n, min(t1s), max(t1s), 100.0*min(t1s)/n, 100.0*max(t1s)/n,
           min(bns), max(bns), 100.0*min(bns)/n, 100.0*max(bns)/n))
    print()

print("As the paper would print it, replicate 1 with the observed range:")
for arm in ARMS:
    n, t1s, bns = summary[arm]
    def fmt(v, lo, hi):
        a, b = 100.0*lo/n, 100.0*hi/n
        return "%.1f%%" % a if lo == hi else "%.1f%% (%.1f-%.1f)" % (100.0*v/n, a, b)
    print("  %-16s top-1 %-22s best-of-10 %s"
          % (arm, fmt(t1s[0], min(t1s), max(t1s)), fmt(bns[0], min(bns), max(bns))))

print()
print("Mean of three, for comparison:")
for arm in ARMS:
    n, t1s, bns = summary[arm]
    print("  %-16s top-1 %.2f%%   best-of-10 %.2f%%   (both need two decimals to differ from rep 1)"
          % (arm, 100.0*sum(t1s)/3/n, 100.0*sum(bns)/3/n))
