"""Did the tighter box stop the poses wandering off the quadruplex?

This is the test that decides whether "the box" is the right explanation for
fault 3. If Smina still puts top poses 15 A from the site inside a 22 A box,
the box was never the cause and the explanation is wrong.

Paired, on the instances BOTH box settings have answered: comparing tight's
partial set against loose's full 204 would confound the box with whichever
instances happen to have finished.
"""
import collections, os, sys
import qc_site as S
import qc_composition as q

PAIRS = [("vina", "out/smina/%s.sdf", "out/smina_tight/%s.sdf"),
         ("vinardo", "out/vinardo/%s.sdf", "out/vinardo_tight/%s.sdf")]
FAR = 15.0


def main():
    S.selftest()
    rows = [l.rstrip("\n").split("\t")
            for l in open("dock/instances.tsv", encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    for name, loose_pat, tight_pat in PAIRS:
        L, T, moved = [], [], []
        for r in rows[1:]:
            inst = r[h["ref_file"]][:-4]
            rp = "prep/ref/%s.sdf" % inst
            lp, tp = loose_pat % inst, tight_pat % inst
            if not (os.path.exists(rp) and os.path.exists(lp)
                    and os.path.exists(tp)):
                continue
            rc = S.centroid(q.read(rp))
            lc = S.centroid(q.read(lp))
            tc = S.centroid(q.read(tp))
            if not (rc and lc and tc):
                continue
            dl = sum((a - b) ** 2 for a, b in zip(rc, lc)) ** 0.5
            dt = sum((a - b) ** 2 for a, b in zip(rc, tc)) ** 0.5
            L.append(dl)
            T.append(dt)
            if dl > FAR or dt > FAR:
                moved.append((inst, dl, dt))
        if not L:
            print("  %s: no paired instances yet" % name)
            continue
        ls, ts = sorted(L), sorted(T)
        n = len(ls)
        print("  %s, paired on %d instances" % (name, n))
        print("    %-7s %8s %8s %8s %8s" % ("box", "median", "90th", "max",
                                            ">15A"))
        print("    %-7s %8.1f %8.1f %8.1f %8d"
              % ("loose", ls[n // 2], ls[int(n * 0.9)], ls[-1],
                 sum(1 for v in L if v > FAR)))
        print("    %-7s %8.1f %8.1f %8.1f %8d"
              % ("tight", ts[n // 2], ts[int(n * 0.9)], ts[-1],
                 sum(1 for v in T if v > FAR)))
        rescued = sum(1 for _, dl, dt in moved if dl > FAR and dt <= FAR)
        broke = sum(1 for _, dl, dt in moved if dt > FAR and dl <= FAR)
        print("    far in loose but not tight: %d" % rescued)
        print("    far in tight but not loose: %d" % broke)
        for inst, dl, dt in sorted(moved, key=lambda x: -x[1])[:6]:
            print("      %-22s loose %5.1f -> tight %5.1f A" % (inst, dl, dt))
        print()


if __name__ == "__main__":
    main()
