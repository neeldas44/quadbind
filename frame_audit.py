"""Re-audit how prep/ref and prep/lig sit relative to their receptor.

The earlier figures ("prep/ref out of frame for 8 of 210") are not trusted:
they came from the same period as a centroid calculation that split a mol2
line on whitespace and silently read the radius as z.  So this re-derives
everything, and asserts its own parsers against known values first.
"""
import glob, math, os, sys

def pdb_heavy(p):
    out = []
    for l in open(p):
        if l.startswith(("ATOM", "HETATM")) and l[76:78].strip().upper() != "H":
            out.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return out

def sdf_heavy(p):
    t = open(p).read().splitlines()
    xs = []
    if any("V30" in l for l in t[:6]):                 # V3000
        on = False
        for l in t:
            if "BEGIN ATOM" in l: on = True; continue
            if "END ATOM" in l:   on = False
            if on and l.startswith("M  V30"):
                f = l.split()
                if f[3].upper() != "H":
                    xs.append((float(f[4]), float(f[5]), float(f[6])))
    else:                                              # V2000
        n = int(t[3][0:3])
        for l in t[4:4 + n]:
            if l[31:34].strip().upper() != "H":
                xs.append((float(l[0:10]), float(l[10:20]), float(l[20:30])))
    return xs

def mol2_heavy(p):
    xs, on = [], False
    for l in open(p):
        if l.startswith("@<TRIPOS>ATOM"): on = True; continue
        if l.startswith("@<TRIPOS>") and on: break
        if on:
            f = l.split()
            if len(f) > 5 and not f[5].upper().startswith("H"):
                xs.append((float(f[2]), float(f[3]), float(f[4])))
    return xs

def cen(xs):
    return tuple(sum(a[i] for a in xs) / len(xs) for i in range(3))

def mindist(A, B):
    return min(math.dist(a, b) for a in A for b in B)

def self_test():
    # A V3000 and a V2000 block with the SAME two heavy atoms must parse alike.
    import tempfile
    v3 = ("x\n  t\n\n  0  0  0  0  0  0            999 V3000\n"
          "M  V30 BEGIN CTAB\nM  V30 BEGIN ATOM\n"
          "M  V30 1 C 1.000 2.000 3.000 0\n"
          "M  V30 2 H 9.000 9.000 9.000 0\n"
          "M  V30 3 O 4.000 5.000 6.000 0\n"
          "M  V30 END ATOM\n")
    v2 = ("x\n  t\n\n  3  0  0  0  0  0            999 V2000\n"
          "    1.0000    2.0000    3.0000 C   0  0\n"
          "    9.0000    9.0000    9.0000 H   0  0\n"
          "    4.0000    5.0000    6.0000 O   0  0\n")
    out = []
    for txt in (v3, v2):
        fd, p = tempfile.mkstemp(suffix=".sdf"); os.close(fd)
        open(p, "w").write(txt)
        out.append(sdf_heavy(p)); os.remove(p)
    assert out[0] == out[1] == [(1.0, 2.0, 3.0), (4.0, 5.0, 6.0)], out
    # mol2: hydrogens dropped, coordinates read from columns 2-4.
    fd, p = tempfile.mkstemp(suffix=".mol2"); os.close(fd)
    open(p, "w").write("@<TRIPOS>ATOM\n 1 C1 1.0 2.0 3.0 C.3 1 RES1 0.0\n"
                       " 2 H1 9.0 9.0 9.0 H 1 RES1 0.0\n@<TRIPOS>BOND\n")
    assert mol2_heavy(p) == [(1.0, 2.0, 3.0)], mol2_heavy(p)
    os.remove(p)
    assert abs(mindist([(0,0,0)], [(3,4,0)]) - 5.0) < 1e-9
    print("self-test ok")

def contact_distances():
    """{instance: closest heavy-atom distance from its deposited pose to its
    receptor}.  The real test of whether an entry is a bound complex."""
    out = {}
    for rp in sorted(glob.glob("prep/ref/*.sdf")):
        inst = os.path.basename(rp)[:-4]
        rec = "prep/rec/%s.pdb" % inst.split("_")[0]
        if os.path.exists(rec):
            out[inst] = mindist(sdf_heavy(rp), pdb_heavy(rec))
    return out


def report():
    rows = []
    for rp in sorted(glob.glob("prep/ref/*.sdf")):
        inst = os.path.basename(rp)[:-4]
        pdb = inst.split("_")[0]
        rec = "prep/rec/%s.pdb" % pdb
        lig = "prep/lig/%s.mol2" % inst
        if not os.path.exists(rec): continue
        R = pdb_heavy(rec); F = sdf_heavy(rp)
        L = mol2_heavy(lig) if os.path.exists(lig) else []
        rows.append((inst,
                     math.dist(cen(R), cen(F)), mindist(F, R),
                     (math.dist(cen(R), cen(L)) if L else None)))

    print("instances audited:", len(rows))
    print()
    print("=== prep/ref, the DEPOSITED pose ===")
    far_c = [r for r in rows if r[1] > 25]
    far_d = [r for r in rows if r[2] > 5.0]
    print("  centroid > 25 A from receptor centroid : %d" % len(far_c))
    for r in far_c: print("      %-24s centroid %.1f  contact %.2f" % (r[0], r[1], r[2]))
    print("  closest heavy-atom contact > 5 A       : %d   <-- the real test of 'bound'" % len(far_d))
    for r in sorted(far_d, key=lambda r: -r[2])[:12]:
        print("      %-24s contact %.2f A" % (r[0], r[2]))
    c = [r[2] for r in rows]
    c.sort()
    print("  contact distance: median %.2f  p90 %.2f  max %.2f" % (c[len(c)//2], c[int(len(c)*0.9)], c[-1]))
    print()
    print("=== prep/lig, LigPrep output (NOT a site definition) ===")
    have = [r for r in rows if r[3] is not None]
    print("  measured: %d ; centroid > 25 A: %d" % (len(have), sum(1 for r in have if r[3] > 25)))


if __name__ == "__main__":
    self_test()
    if "--self-test" not in sys.argv:
        report()
