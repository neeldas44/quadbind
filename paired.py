"""Regenerate every paired test RESULTS.md quotes, from pose_rmsd.tsv.

These were computed in throwaway scripts, which is how the exclusion figures
and the centroid count went stale: a number nobody can re-derive in one
command is a number that drifts. This re-derives all of them, so after any
re-score the table in RESULTS.md can be checked against one run of this.

    python3 paired.py              every comparison, plus the clean/flagged split
    python3 paired.py --self-test

Test: exact two-sided binomial on the discordant pairs, which is McNemar's
test without the chi-squared approximation -- the discordant counts here are
small enough (12 to 59) that the approximation is not safe.
"""
import csv, sys
from math import comb

PAIRS = [("sp", "default", "Glide SP vs RxDock"),
         ("sp", "vinardo", "Glide SP vs Vinardo"),
         ("sp", "vina", "Glide SP vs Vina"),
         ("sp", "xp", "Glide SP vs Glide XP"),
         ("sp", "sp_na", "Glide SP vs SP+NA"),
         ("xp", "xp_na", "Glide XP vs XP+NA"),
         ("default", "vinardo", "RxDock vs Vinardo")]


def binom_two_sided(k, n):
    """Exact two-sided binomial p at q=0.5: sum of all outcomes no more likely."""
    if n == 0:
        return 1.0
    probs = [comb(n, i) / 2.0 ** n for i in range(n + 1)]
    return min(1.0, sum(p for p in probs if p <= probs[k] + 1e-12))


def load(path="pose_rmsd.tsv"):
    rows = {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rows[(r["instance"], r["arm"])] = r
    return rows


# The clean/flagged split uses SIX of the ten flags in flags.tsv, and the
# choice is not arbitrary: these are the ones that say something is doubtful
# about the COMPLEX. EXCLUDED is not here because those rows are not scored at
# all; OVERSIZE, RAISED_CUT and SPECIAL describe how an instance is handled,
# not whether its answer can be trusted. Taking all ten instead gives 85 of
# 206 rather than 65 of 210 and quietly redefines every figure in the split,
# which is exactly the drift this script exists to prevent.
SPLIT_FLAGS = {"METAL", "NO_CHANNEL_ION", "AMBIGUOUS_REF", "ASSEMBLY_NEEDED",
               "MULTI_POSITION", "COVALENT"}


def flagged():
    out = set()
    try:
        with open("flags.tsv", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["flag"] in SPLIT_FLAGS:
                    out.add(r["instance"])
    except OSError:
        pass
    if out and len(out) != 65:
        print("WARNING: split covers %d instances, RESULTS.md says 65" % len(out),
              file=sys.stderr)
    return out


def test(rows, a, b, col, subset=None):
    """(n_shared, a_only, b_only, p, a_hits, b_hits) on instances both answered."""
    insts = sorted({i for (i, arm) in rows if arm == a} & {i for (i, arm) in rows if arm == b})
    if subset is not None:
        insts = [i for i in insts if i in subset]
    ao = bo = ah = bh = 0
    for i in insts:
        x = rows[(i, a)][col] == "1"
        y = rows[(i, b)][col] == "1"
        ah += x
        bh += y
        if x and not y:
            ao += 1
        elif y and not x:
            bo += 1
    return len(insts), ao, bo, binom_two_sided(ao, ao + bo), ah, bh


def report(rows):
    flg = flagged()
    allinst = {i for (i, _) in rows}
    clean = allinst - flg
    for col, label in (("hit_best", "best-of-10"), ("hit_top1", "top-1")):
        print("\n== %s, all instances both arms answered" % label)
        print("%-26s %-16s %-12s %8s  %s" % ("comparison", "hits", "discordant", "p", "verdict"))
        for a, b, name in PAIRS:
            n, ao, bo, p, ah, bh = test(rows, a, b, col)
            print("%-26s %-16s %-12s %8.3f  %s"
                  % (name, "%d/%d vs %d/%d" % (ah, n, bh, n), "%d : %d" % (ao, bo), p,
                     "real" if p < 0.05 else "not a difference"))
    print("\n== clean vs flagged, best-of-10 (the split that showed the tie is two effects)")
    print("%-26s %-26s %-26s" % ("comparison", "clean", "flagged"))
    for a, b, name in PAIRS:
        nc, aoc, boc, pc, _, _ = test(rows, a, b, "hit_best", clean)
        nf, aof, bof, pf, _, _ = test(rows, a, b, "hit_best", flg)
        print("%-26s %-26s %-26s"
              % (name, "n=%-4d %2d:%-2d p=%.3f" % (nc, aoc, boc, pc),
                 "n=%-4d %2d:%-2d p=%.3f" % (nf, aof, bof, pf)))
    print("\n== best-of-10 by subset, per arm (the table at the head of the split section)")
    print("%-16s %-18s %-18s %s" % ("arm", "clean", "flagged", "all"))
    for arm in ("sp", "sp_na", "xp", "xp_na", "default", "vina", "vinardo",
                "vina_tight", "vinardo_tight"):
        ks = [i for (i, a) in rows if a == arm]
        def rate(sub):
            v = [i for i in ks if i in sub]
            if not v:
                return "-", 0
            h = sum(1 for i in v if rows[(i, arm)]["hit_best"] == "1")
            return "%.1f%%" % (100.0 * h / len(v)), len(v)
        rc, nc = rate(clean)
        rf, nf = rate(flg)
        ra, na = rate(set(ks))
        print("%-16s %-18s %-18s %s (n=%d)"
              % (arm, "%s (n=%d)" % (rc, nc), "%s (n=%d)" % (rf, nf), ra, na))
    print("\n%d instances total, %d flagged, %d clean" % (len(allinst), len(allinst & flg), len(clean)))


def self_test():
    # Symmetric discordance can never be significant; lopsided must be.
    assert abs(binom_two_sided(5, 10) - 1.0) < 1e-9
    assert binom_two_sided(0, 10) < 0.01
    assert binom_two_sided(0, 0) == 1.0
    # 27:30 is the published tie; 39:19 the published real difference.
    assert abs(binom_two_sided(27, 57) - 0.791) < 0.001, binom_two_sided(27, 57)
    assert abs(binom_two_sided(19, 58) - 0.012) < 0.001, binom_two_sided(19, 58)
    # Two arms that agree on everything have no discordant pairs at all.
    rows = {("A", "x"): {"hit_best": "1", "hit_top1": "0"},
            ("A", "y"): {"hit_best": "1", "hit_top1": "0"}}
    assert test(rows, "x", "y", "hit_best") == (1, 0, 0, 1.0, 1, 1)
    print("self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        self_test()
    else:
        self_test()
        report(load())
