"""Independent sanity bound on every RMSD, plus a paired test on the headline.

RMSD between two point sets is never smaller than the distance between their
centroids. That is arithmetic, not a property of obrms, so it catches a value
that is too low -- the one way a bad graph match could flatter a result -- with
no trust in the tool that produced it.

The paired test asks whether the top two arms actually differ, because 45.0%
and 45.6% on 169 instances is one instance, and publishing that as a ranking
is how a result gets retracted.
"""
import collections, gzip, math, os, sys
import qc_composition as q
import pose_bonds

# Keys are the arm names as they appear in pose_rmsd.tsv, not the program
# names. RxDock's arm is called "default" there, so the old "rxdock" key
# matched nothing and all 206 RxDock rows were skipped without a word --
# which is also why the sp-vs-rxdock line below read "0 shared". The two
# tight-box arms were simply never added. 1112 rows were checked where
# 1718 were available.
ARMS = {"sp": "glide/dock_sp/%s_lib.sdfgz",
        "sp_na": "glide/dock_sp_na/%s_lib.sdfgz",
        "xp": "glide/dock_xp/%s_lib.sdfgz",
        "xp_na": "glide/dock_xp_na/%s_lib.sdfgz",
        "default": "out/rxdock/%s.sd",
        "vina": "out/smina/%s.sdf",
        "vinardo": "out/vinardo/%s.sdf",
        "vina_tight": "out/smina_tight/%s.sdf",
        "vinardo_tight": "out/vinardo_tight/%s.sdf"}


def centroid(mol):
    pts = []
    inb = False
    if "V3000" in mol:
        for l in mol.split("\n"):
            s = l.strip()
            if s.endswith("BEGIN ATOM"):
                inb = True
                continue
            if s.endswith("END ATOM"):
                break
            if inb and s.startswith("M  V30"):
                f = s.split()
                if len(f) >= 7 and f[3] != "H":
                    pts.append((float(f[4]), float(f[5]), float(f[6])))
    else:
        L = mol.split("\n")
        if len(L) < 4:
            return None
        try:
            na = int(L[3][0:3])
        except ValueError:
            return None
        for l in L[4:4 + na]:
            if len(l) >= 34 and l[31:34].strip() != "H":
                pts.append((float(l[0:10]), float(l[10:20]), float(l[20:30])))
    if not pts:
        return None
    n = len(pts)
    return tuple(sum(p[i] for p in pts) / n for i in range(3))


def selftest():
    a = "x\ny\n\n  2  0  0  0  0  0            999 V2000\n" \
        "    0.0000    0.0000    0.0000 C   0  0\n" \
        "    2.0000    0.0000    0.0000 C   0  0\n"
    c = centroid(a)
    assert c and abs(c[0] - 1.0) < 1e-9, c
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    rows = [l.rstrip("\n").split("\t")
            for l in open("pose_rmsd.tsv", encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    viol, checked, infs = [], 0, collections.Counter()
    hits = collections.defaultdict(dict)
    for r in rows[1:]:
        inst, arm = r[h["instance"]], r[h["arm"]]
        try:
            top1 = float(r[h["top1_rmsd"]])
        except ValueError:
            continue
        hits[arm][inst] = (r[h["hit_best"]] in ("1", "True", "yes"))
        if math.isinf(top1):
            infs[arm] += 1
            continue
        pat = ARMS.get(arm)
        rp = "prep/ref/%s.sdf" % inst
        if not pat or not os.path.exists(rp) or not os.path.exists(pat % inst):
            continue
        rc = centroid(q.read(rp).split("$$$$")[0])
        pc = centroid(q.read(pat % inst).split("$$$$")[0])
        if not rc or not pc:
            continue
        d = math.dist(rc, pc)
        checked += 1
        if top1 + 1e-6 < d:
            viol.append((inst, arm, top1, d))
    print("  RMSDs checked against the centroid bound: %d" % checked)
    print("  values BELOW their centroid distance (impossible): %d" % len(viol))
    for inst, arm, v, d in viol[:10]:
        print("    %-22s %-8s rmsd=%.3f < centroid gap %.3f" % (inst, arm, v, d))
    print()
    print("  remaining unscoreable (inf) by arm:")
    for a in sorted(infs):
        print("    %-10s %d" % (a, infs[a]))

    # paired comparison, best-of-N, on instances BOTH arms answered
    print()
    for x, y in (("sp", "default"), ("sp", "sp_na"), ("xp", "xp_na")):
        both = set(hits[x]) & set(hits[y])
        b = sum(1 for i in both if hits[x][i] and not hits[y][i])
        c = sum(1 for i in both if hits[y][i] and not hits[x][i])
        n = b + c
        # two-sided exact binomial on the discordant pairs
        if n:
            p = sum(math.comb(n, k) for k in range(0, min(b, c) + 1)) / 2 ** n * 2
            p = min(1.0, p)
        else:
            p = 1.0
        print("  %s vs %s on %d shared: %s better on %d, %s on %d, p = %.3f%s"
              % (x, y, len(both), x, b, y, c, p,
                 "" if p < 0.05 else "   -> NOT a difference"))


if __name__ == "__main__":
    main()
