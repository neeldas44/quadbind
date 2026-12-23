"""Decide which instances leave the benchmark, by one rule applied to all.

A docking benchmark may only exclude an entry for a reason that has nothing
to do with how well the programs did on it, and the reason has to be written
down. Picking entries by hand after seeing the scores is how benchmarks get
quietly tuned.

The rule: an instance is excluded if the receptor the programs were given is
not the structure that was deposited, near the ligand. Concretely, a deposited
heavy atom within 8 A of the ligand with no prepared atom within 0.35 A of it,
other than atoms the audited phosphate repair removed. Alternate conformations
past the first are not losses -- prepwizard keeps one, as it should.

Channel ions are counted separately and are fatal on their own: a quadruplex
without its central cation is a different molecule, not a worse model of the
same one.

Distance to the ligand is what matters, not the total. 8G2N is missing 34
deposited atoms overall yet none near its site, and every program posed it;
7OTB is missing 11 at the site. Counting totals would have cut the wrong one.

Run:  $SCHRODINGER/run exclusions.py [--selftest]
"""
import os, sys, csv, collections
from schrodinger import structure

CUT2 = 0.35 ** 2
NEAR2 = 8.0 ** 2
CELL = 1.0
# By ELEMENT, never by residue name. prepwizard writes the residue of a
# placed potassium as "K Z", so a name match found none of them and the rule
# proposed cutting half the benchmark for losing ions that were all there.
CATIONS = {"K", "NA", "TL", "SR", "BA", "RB", "CS"}


def hashed(points):
    g = collections.defaultdict(list)
    for p in points:
        g[(int(p[0] // CELL), int(p[1] // CELL), int(p[2] // CELL))].append(p)
    return g


def present(g, p):
    bx, by, bz = int(p[0] // CELL), int(p[1] // CELL), int(p[2] // CELL)
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                for q in g.get((bx + dx, by + dy, bz + dz), ()):
                    if ((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2
                            + (p[2] - q[2]) ** 2) < CUT2:
                        return True
    return False


def deposited(path):
    """Heavy atoms of the first alternate conformation: (name, element, xyz)."""
    out = []
    for l in open(path, encoding="utf-8", errors="replace"):
        if not l.startswith(("ATOM", "HETATM")):
            continue
        nm = l[12:16].strip()
        if (l[76:78].strip() or nm[:1]).upper() == "H":
            continue
        if l[16] not in (" ", "A"):
            continue
        try:
            el = (l[76:78].strip() or nm[:1]).upper()
            out.append((nm, el,
                        (float(l[30:38]), float(l[38:46]), float(l[46:54]))))
        except ValueError:
            pass
    return out


def selftest():
    g = hashed([(0.0, 0.0, 0.0), (5.0, 5.0, 5.0)])
    assert present(g, (0.1, 0.0, 0.0)) is True       # 0.1 A away, same atom
    assert present(g, (0.5, 0.0, 0.0)) is False      # 0.5 A away, not it
    # A point in a neighbouring cell must still be found, or atoms sitting
    # just across a cell boundary read as missing and the rule cuts entries
    # that are perfectly fine.
    g2 = hashed([(0.99, 0.0, 0.0)])
    assert present(g2, (1.01, 0.0, 0.0)) is True
    print("self-test OK", file=sys.stderr)


def main():
    if "--selftest" in sys.argv:
        return selftest()
    selftest()
    rows = [l.rstrip("\n").split("\t")
            for l in open("dock/instances.tsv", encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    repaired = {}
    f = "prep/phosphate_fix.tsv"
    if os.path.exists(f):
        for r in list(csv.reader(open(f, encoding="utf-8"), delimiter="\t"))[1:]:
            if len(r) >= 4 and r[3] == "phosphate only":
                repaired[r[0]] = {"P", "OP1", "OP2", "OP3"}
    cache = {}
    out = []
    for r in rows[1:]:
        pdb = r[0]
        inst = r[h["ref_file"]][:-4]
        mae = "prep/rec/%s.mae" % pdb
        dep = "dock/receptor/%s.pdb" % pdb
        lig = "dock/ref/%s.pdb" % inst
        if not all(os.path.exists(x) for x in (mae, dep, lig)):
            continue
        if pdb not in cache:
            pts, ions = [], 0
            for st in structure.StructureReader(mae):
                for a in st.atom:
                    if a.element != "H":
                        pts.append(a.xyz)
                    if a.element.upper() in CATIONS:
                        ions += 1
            cache[pdb] = (hashed(pts), ions, deposited(dep))
        g, ions, dep_atoms = cache[pdb]
        want_ions = sum(1 for _, el, _ in dep_atoms if el in CATIONS)
        L = [p for _, _, p in deposited(lig)]
        allowed = repaired.get(pdb, set())
        lost = []
        for nm, el, p in dep_atoms:
            if not any((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2
                       + (p[2] - q[2]) ** 2 < NEAR2 for q in L):
                continue
            if not present(g, p) and nm not in allowed:
                lost.append(nm)
        why = []
        if ions < want_ions:
            why.append("channel ions %d of %d" % (ions, want_ions))
        if lost:
            why.append("%d site atoms missing (%s)"
                       % (len(lost), ",".join(sorted(set(lost))[:6])))
        if why:
            out.append([pdb, inst, "; ".join(why)])
    with open("excluded.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["pdb_id", "instance", "reason"])
        w.writerows(out)
    print("excluded %d instances across %d entries"
          % (len(out), len({r[0] for r in out})))
    for r in out:
        print("  %-22s %s" % (r[1], r[2]))


if __name__ == "__main__":
    main()
