"""Do the poses land in the crystallographic site at all?

A pose can be geometrically valid and still be in the wrong place: a grid
centred on the wrong atom, or a receptor whose site was never where we
thought, puts every pose tens of angstroms away. Centroid-to-centroid
distance against the deposited ligand catches that, and it is independent of
RMSD, which answers a different question.
"""
import collections, gzip, os, sys
import qc_composition as q

ARMS = q.ARMS


def centroid(text):
    lines = text.split("\n")
    if len(lines) < 4:
        return None
    pts = []
    c = lines[3]
    if "V3000" in c:
        inb = False
        for l in lines:
            s = l.strip()
            if s.endswith("BEGIN ATOM"):
                inb = True
                continue
            if s.endswith("END ATOM"):
                break
            if inb:
                f = s.split()
                if len(f) >= 7 and f[3] != "H":
                    pts.append(tuple(float(x) for x in f[4:7]))
    else:
        try:
            na = int(c[0:3])
        except ValueError:
            return None
        for l in lines[4:4 + na]:
            if len(l) >= 34 and l[31:34].strip() != "H":
                pts.append((float(l[0:10]), float(l[10:20]), float(l[20:30])))
    if not pts:
        return None
    n = len(pts)
    return (sum(p[0] for p in pts) / n, sum(p[1] for p in pts) / n,
            sum(p[2] for p in pts) / n)


def selftest():
    v2 = ("x\n y\n\n  2  0  0  0  0  0            999 V2000\n"
          "    0.0000    0.0000    0.0000 C   0  0\n"
          "    2.0000    0.0000    0.0000 C   0  0\n")
    c = centroid(v2)
    assert c and abs(c[0] - 1.0) < 1e-6 and abs(c[1]) < 1e-6, c
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    rows = [l.rstrip("\n").split("\t")
            for l in open("dock/instances.tsv", encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    far = collections.defaultdict(list)
    dist = collections.defaultdict(list)
    for r in rows[1:]:
        inst = r[h["ref_file"]][:-4]
        rp = "prep/ref/%s.sdf" % inst
        if not os.path.exists(rp):
            continue
        rc = centroid(q.read(rp))
        if not rc:
            continue
        for arm, (d, pat) in ARMS.items():
            p = os.path.join(d, pat % inst)
            if not os.path.exists(p):
                continue
            pc = centroid(q.read(p))
            if not pc:
                continue
            dd = sum((a - b) ** 2 for a, b in zip(rc, pc)) ** 0.5
            dist[arm].append(dd)
            if dd > 15.0:
                far[arm].append((inst, dd))
    print("  %-10s %5s %8s %8s %8s %7s" % ("arm", "n", "median", "90th",
                                           "max", ">15A"))
    for arm in sorted(dist):
        v = sorted(dist[arm])
        print("  %-10s %5d %8.1f %8.1f %8.1f %7d"
              % (arm, len(v), v[len(v) // 2], v[int(len(v) * 0.9)], v[-1],
                 len(far[arm])))
    print()
    for arm in sorted(far):
        for inst, dd in sorted(far[arm], key=lambda x: -x[1])[:4]:
            print("    %-10s %-22s %.1f A from the crystal ligand"
                  % (arm, inst, dd))


if __name__ == "__main__":
    main()
