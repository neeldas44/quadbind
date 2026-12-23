"""Every arm against every other arm, paired, with an exact test.

A table of percentages invites readers to rank arms that are not separable.
This computes the full matrix so the paper can say which differences are real
and, more importantly, which are not -- on the instances BOTH arms answered,
since the arms answer different numbers of them.

Exact two-sided binomial on the discordant pairs (McNemar without the
chi-square approximation, which is wrong at these counts).
"""
import collections
import math
import sys

ORDER = ["sp", "sp_na", "xp", "xp_na", "default",
         "vinardo", "vinardo_tight", "vina", "vina_tight"]
LABEL = {"sp": "Glide SP", "sp_na": "Glide SP+NA", "xp": "Glide XP",
         "xp_na": "Glide XP+NA", "default": "RxDock",
         "vinardo": "Vinardo", "vinardo_tight": "Vinardo/Glide box",
         "vina": "Vina", "vina_tight": "Vina/Glide box"}


def load():
    rows = [l.rstrip("\n").split("\t")
            for l in open("pose_rmsd.tsv", encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    drop = {l.split("\t")[1]
            for l in open("excluded.tsv", encoding="utf-8").read().splitlines()[1:]
            if "\t" in l}
    d = collections.defaultdict(dict)
    for r in rows[1:]:
        inst = r[h["instance"]]
        if inst in drop:
            continue
        d[r[h["arm"]]][inst] = (
            r[h["hit_top1"]] in ("1", "True", "yes"),
            r[h["hit_best"]] in ("1", "True", "yes"))
    return d


def exact_p(b, c):
    """Two-sided exact binomial on b discordant one way, c the other."""
    n = b + c
    if n == 0:
        return 1.0
    tail = sum(math.comb(n, k) for k in range(0, min(b, c) + 1))
    return min(1.0, 2.0 * tail / 2 ** n)


def selftest():
    assert abs(exact_p(0, 0) - 1.0) < 1e-12
    # 9 vs 0 is the Vinardo top-1 loss; must come out at 2/2^9
    assert abs(exact_p(9, 0) - 2 / 512) < 1e-12, exact_p(9, 0)
    assert abs(exact_p(1, 1) - 1.0) < 1e-12
    # symmetric in its arguments
    assert exact_p(7, 2) == exact_p(2, 7)
    print("self-test OK", file=sys.stderr)


def matrix(d, k, title):
    print()
    print("  %s -- p values, paired; blank where not separable at 0.05" % title)
    arms = [a for a in ORDER if a in d]
    print("    %-18s" % "" + "".join("%9s" % a[:8] for a in arms))
    for x in arms:
        cells = []
        for y in arms:
            if x == y:
                cells.append("%9s" % "-")
                continue
            both = set(d[x]) & set(d[y])
            b = sum(1 for i in both if d[x][i][k] and not d[y][i][k])
            c = sum(1 for i in both if d[y][i][k] and not d[x][i][k])
            p = exact_p(b, c)
            if p < 0.05:
                better = ">" if b > c else "<"
                cells.append("%9s" % ("%s%.3f" % (better, p)))
            else:
                cells.append("%9s" % ".")
        print("    %-18s" % LABEL[x] + "".join(cells))


def main():
    selftest()
    d = load()
    matrix(d, 0, "TOP-1")
    matrix(d, 1, "BEST-OF-10")
    print()
    print("  '>' means the row arm is better, '<' worse. '.' = not separable.")
    print()
    # does anything beat Glide SP or RxDock on best-of-10?
    for ref in ("sp", "default"):
        beats = []
        for y in d:
            if y == ref:
                continue
            both = set(d[ref]) & set(d[y])
            b = sum(1 for i in both if d[ref][i][1] and not d[y][i][1])
            c = sum(1 for i in both if d[y][i][1] and not d[ref][i][1])
            if exact_p(b, c) < 0.05 and c > b:
                beats.append((y, exact_p(b, c)))
        print("  arms significantly BETTER than %s on best-of-10: %s"
              % (LABEL[ref], ", ".join("%s (p=%.4f)" % (LABEL[a], p)
                                       for a, p in beats) or "none"))


if __name__ == "__main__":
    main()
