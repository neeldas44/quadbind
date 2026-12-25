"""The analysis the per-arm tables do not answer.

Three questions a benchmark paper has to answer that a league table cannot:

  1. When a program fails, did it fail to GENERATE the right pose or fail to
     RANK it first? top-1 against best-of-10 separates those, and the answer
     decides what the field should work on.
  2. Is the difficulty in the programs or in the complexes? If the same
     complexes defeat every program, the benchmark is measuring the target,
     not the software.
  3. Does a consensus over programs beat any single one? If so the paper has
     a recommendation; if not, that is worth saying too.

    python3 analyse.py
    python3 analyse.py --self-test
"""
import csv, collections, sys

ARMS = ["sp", "sp_na", "xp", "xp_na", "default", "vina", "vinardo",
        "vina_tight", "vinardo_tight"]
NAME = {"sp": "Glide SP", "sp_na": "Glide SP+NA", "xp": "Glide XP",
        "xp_na": "Glide XP+NA", "default": "RxDock", "vina": "Vina",
        "vinardo": "Vinardo", "vina_tight": "Vina, tight",
        "vinardo_tight": "Vinardo, tight"}
# The four independent programs, for consensus: the +NA and tight arms are the
# same program under a different setting, so counting them would weight Glide
# and Smina twice over and call it agreement.
INDEP = ["sp", "default", "vina", "vinardo"]


def load(path="pose_rmsd.tsv"):
    hit = collections.defaultdict(dict)
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        hit[r["arm"]][r["instance"]] = (r["hit_top1"] == "1", r["hit_best"] == "1")
    return hit


def sampling_vs_scoring(hit):
    print("== 1. Sampling or scoring?")
    print("   best-of-10 is what the search FOUND; top-1 is what the function RANKED.")
    print()
    print("%-16s %5s %8s %8s %10s %10s" %
          ("arm", "n", "top-1", "best-10", "found but", "recovered"))
    print("%-16s %5s %8s %8s %10s %10s" %
          ("", "", "", "", "misranked", "of found"))
    for a in ARMS:
        v = hit[a]
        n = len(v)
        t1 = sum(1 for x in v.values() if x[0])
        bn = sum(1 for x in v.values() if x[1])
        gap = bn - t1
        print("%-16s %5d %7.1f%% %7.1f%% %9.1f%% %9.1f%%"
              % (NAME[a], n, 100.0*t1/n, 100.0*bn/n, 100.0*gap/n, 100.0*t1/bn if bn else 0))
    print()
    print("   The last column is the share of complexes where a good pose was")
    print("   generated AND ranked first. Everything short of 100% is a scoring")
    print("   failure on a pose the program already had in hand.")


def difficulty(hit):
    print("\n== 2. Is the difficulty in the programs or the complexes?")
    ins = sorted(set(hit["default"]) )
    per = {}
    for i in ins:
        got = [a for a in INDEP if i in hit[a] and hit[a][i][1]]
        per[i] = len(got)
    dist = collections.Counter(per.values())
    tot = len(ins)
    print("   over the %d instances RxDock answered, counting the four independent"
          % tot)
    print("   programs (Glide SP, RxDock, Vina, Vinardo) on best-of-10:")
    for k in range(len(INDEP), -1, -1):
        n = dist.get(k, 0)
        print("     solved by %d of 4: %4d instances  (%4.1f%%)" % (k, n, 100.0*n/tot))
    none = [i for i, v in per.items() if v == 0]
    allf = [i for i, v in per.items() if v == len(INDEP)]
    print("   solved by NONE: %d (%.1f%%)   solved by ALL FOUR: %d (%.1f%%)"
          % (len(none), 100.0*len(none)/tot, len(allf), 100.0*len(allf)/tot))
    return none, allf, per


def consensus(hit):
    print("\n== 3. Does a consensus beat the best single program?")
    ins = [i for i in hit["default"] if all(i in hit[a] for a in INDEP)]
    n = len(ins)
    print("   on the %d instances all four independent programs answered:" % n)
    for a in INDEP:
        t1 = sum(1 for i in ins if hit[a][i][0])
        bn = sum(1 for i in ins if hit[a][i][1])
        print("     %-12s top-1 %5.1f%%   best-10 %5.1f%%"
              % (NAME[a], 100.0*t1/n, 100.0*bn/n))
    # "Any program's top pose is right" is the ceiling a perfect chooser reaches.
    anyt1 = sum(1 for i in ins if any(hit[a][i][0] for a in INDEP))
    anybn = sum(1 for i in ins if any(hit[a][i][1] for a in INDEP))
    best_t1 = max(sum(1 for i in ins if hit[a][i][0]) for a in INDEP)
    best_bn = max(sum(1 for i in ins if hit[a][i][1]) for a in INDEP)
    print("     %-12s top-1 %5.1f%%   best-10 %5.1f%%   <- any of the four"
          % ("UNION", 100.0*anyt1/n, 100.0*anybn/n))
    print("   headroom over the best single program: top-1 %+.1f points, best-10 %+.1f"
          % (100.0*(anyt1-best_t1)/n, 100.0*(anybn-best_bn)/n))
    maj = sum(1 for i in ins if sum(hit[a][i][0] for a in INDEP) >= 3)
    print("   a 3-of-4 majority on top-1 is right for %d instances (%.1f%%), which is"
          % (maj, 100.0*maj/n))
    print("   what a consensus without an oracle could actually deliver.")


def self_test():
    h = {"sp": {"A": (True, True), "B": (False, True)},
         "default": {"A": (False, True), "B": (False, False)},
         "vina": {"A": (False, False), "B": (False, False)},
         "vinardo": {"A": (True, True), "B": (False, False)}}
    # A is found by three of four on best-of-10, B by one.
    got = [a for a in INDEP if h[a]["A"][1]]
    assert len(got) == 3, got
    assert [a for a in INDEP if h[a]["B"][1]] == ["sp"]
    # Union on top-1 must be at least the best single arm.
    assert sum(1 for i in ("A", "B") if any(h[a][i][0] for a in INDEP)) == 1
    print("self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        self_test(); raise SystemExit(0)
    self_test()
    h = load()
    sampling_vs_scoring(h)
    none, allf, per = difficulty(h)
    consensus(h)
