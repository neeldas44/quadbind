"""Put back the metal-ligand bonds that Glide XP strips out of its poses.

XP writes the same 80 atoms as SP for 2MCC_RUL_A101 but 132 bonds instead of
144 -- exactly the twelve Ru-N coordination bonds missing, two octahedral
centres' worth. obrms cannot match a fragmented pose against a connected
reference, so it returns inf and the instance is recorded as a miss. Eighteen
XP instances were lost that way, all of them metal complexes, for a reason
that has nothing to do with XP's scoring.

The repair is the same rule used to prepare the ligands: a metal and a
non-metal heavy atom within 2.6 A are bonded. Order 1, because V3000 here
feeds obrms, which cares about connectivity and not bond order.

Pure stdlib so it can run inside WSL beside obrms.
"""
import re
import sys

METALS = {"Ru", "Pt", "Au", "Cu", "Ni"}
CUT2 = 2.60 ** 2


def _atoms(mol):
    """[(idx, element, (x,y,z))] from a V3000 atom block."""
    out, inb = [], False
    for l in mol.split("\n"):
        s = l.strip()
        if s.endswith("BEGIN ATOM"):
            inb = True
            continue
        if s.endswith("END ATOM"):
            break
        if inb and s.startswith("M  V30"):
            f = s.split()
            if len(f) >= 7:
                out.append((int(f[2]), f[3],
                            (float(f[4]), float(f[5]), float(f[6]))))
    return out


def _bonds(mol):
    out, inb = set(), False
    for l in mol.split("\n"):
        s = l.strip()
        if s.endswith("BEGIN BOND"):
            inb = True
            continue
        if s.endswith("END BOND"):
            break
        if inb and s.startswith("M  V30"):
            f = s.split()
            if len(f) >= 6:
                out.add(frozenset((int(f[4]), int(f[5]))))
    return out


def repair_mol(mol):
    """Add the missing metal-donor bonds to one V3000 molecule block."""
    if "V3000" not in mol:
        return mol, 0
    atoms = _atoms(mol)
    if not atoms:
        return mol, 0
    mets = [a for a in atoms if a[1] in METALS]
    if not mets:
        return mol, 0
    have = _bonds(mol)
    nb = len(have)
    add = []
    for mi, _, mp in mets:
        for ai, ae, ap in atoms:
            if ai == mi or ae == "H" or ae in METALS:
                continue
            d2 = sum((x - y) ** 2 for x, y in zip(mp, ap))
            if d2 <= CUT2 and frozenset((mi, ai)) not in have:
                add.append((mi, ai))
                have.add(frozenset((mi, ai)))
    if not add:
        return mol, 0
    lines = mol.split("\n")
    out, done = [], False
    idx = nb
    for l in lines:
        if l.strip().endswith("END BOND") and not done:
            for mi, ai in add:
                idx += 1
                out.append("M  V30 %d 1 %d %d" % (idx, mi, ai))
            done = True
        out.append(l)
    txt = "\n".join(out)
    # COUNTS must agree with the block, or readers trust the header and stop
    # early -- which would hide the repair behind a file that parses.
    txt = re.sub(r"(M  V30 COUNTS\s+\d+\s+)(\d+)",
                 lambda m: m.group(1) + str(nb + len(add)), txt, count=1)
    return txt, len(add)


def repair_file(src, dst):
    text = open(src, encoding="utf-8", errors="replace").read()
    parts = text.split("$$$$")
    out, total = [], 0
    for p in parts:
        if not p.strip():
            out.append(p)
            continue
        fixed, n = repair_mol(p)
        total += n
        out.append(fixed)
    with open(dst, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("$$$$".join(out))
    return total



# ---------------------------------------------------------------------------
# Fixed topology: the other way to make the two sides comparable.
#
# repair_mol above adds a metal-donor bond wherever the pose puts a donor
# inside 2.60 A. The reference's bonds, by contrast, were decided once when it
# was prepared. For a ligand whose donors sit near that threshold there is
# therefore no single reference that matches every pose, and eleven rows score
# inf for that reason alone -- see METALS.md. Removing the metal bonds from
# BOTH sides takes the threshold out of the comparison entirely: the metal is
# still an atom and still contributes to the RMSD, it is just no longer bonded
# to anything, identically on both sides.
#
# Metal-METAL bonds go as well, not just metal-donor. 5MVB_AUZ is Auoxo6,
# "two bipyridyl gold(III) moieties connected through a dioxo bridge": there is
# no Au-Au bond in it. The reference has one anyway, because the two gold
# centres sit inside the threshold in the crystal, and the XP pose does not --
# which is the entire reason 5MVB_AUZ_A103 still scored inf with metal-donor
# bonds stripped from both sides. Removing every bond that touches a metal
# leaves each metal an isolated atom on both sides, so no perception decision
# about metals enters the comparison at all.
#
# Handles V2000 as well as V3000 because the two sides are not in the same
# format: references and Glide poses are V3000, RxDock and Smina poses V2000.
# repair_mol only ever touched V3000, which is why the Smina and RxDock arms
# were already being compared on a de facto different rule from Glide's.


def _v2000_counts(line):
    """(natoms, nbonds) from a V2000 counts line, which is fixed-width."""
    return int(line[0:3]), int(line[3:6])


def strip_mol(mol):
    """Remove every metal-nonmetal bond from one molecule block.

    Returns (text, n_removed). Atom indices are never renumbered, so the atom
    order obrms sees is unchanged and only the connectivity moves.
    """
    if not mol.strip():
        return mol, 0
    if "V3000" in mol:
        atoms = _atoms(mol)
        if not atoms:
            return mol, 0
        met = {i for i, e, _ in atoms if e in METALS}
        if not met:
            return mol, 0
        out, inb, removed = [], False, 0
        for l in mol.split("\n"):
            s = l.strip()
            if s.endswith("BEGIN BOND"):
                inb = True
                out.append(l)
                continue
            if s.endswith("END BOND"):
                inb = False
                out.append(l)
                continue
            if inb and s.startswith("M  V30"):
                f = s.split()
                if len(f) >= 6 and (int(f[4]) in met or int(f[5]) in met):
                    removed += 1
                    continue
            out.append(l)
        if not removed:
            return mol, 0
        txt = "\n".join(out)
        # Renumber the surviving bond entries and fix COUNTS, or a reader that
        # trusts the header stops early and the strip hides behind a file that
        # still parses.
        n = [0]

        def renum(m):
            n[0] += 1
            return "M  V30 %d " % n[0]

        txt = re.sub(r"M  V30 (\d+) (?=\d+ \d+ \d+)", renum, txt)
        nb = len(_bonds(mol)) - removed
        txt = re.sub(r"(M  V30 COUNTS\s+\d+\s+)(\d+)",
                     lambda m: m.group(1) + str(nb), txt, count=1)
        return txt, removed

    # V2000: atoms are one fixed-width line each, then nbonds bond lines.
    lines = mol.split("\n")
    ci = None
    for i, l in enumerate(lines):
        if l.rstrip().endswith("V2000"):
            ci = i
            break
    if ci is None:
        return mol, 0
    na, nb = _v2000_counts(lines[ci])
    met = set()
    for k in range(na):
        l = lines[ci + 1 + k]
        if len(l) >= 34 and l[31:34].strip() in METALS:
            met.add(k + 1)
    if not met:
        return mol, 0
    keep, removed = [], 0
    for k in range(nb):
        l = lines[ci + 1 + na + k]
        a, b = int(l[0:3]), int(l[3:6])
        if a in met or b in met:
            removed += 1
            continue
        keep.append(l)
    if not removed:
        return mol, 0
    head = lines[:ci]
    counts = "%3d%3d" % (na, nb - removed) + lines[ci][6:]
    body = lines[ci + 1:ci + 1 + na] + keep + lines[ci + 1 + na + nb:]
    return "\n".join(head + [counts] + body), removed


def strip_file(src, dst):
    text = open(src, encoding="utf-8", errors="replace").read()
    parts = text.split("$$$$")
    out, total = [], 0
    for p in parts:
        if not p.strip():
            out.append(p)
            continue
        fixed, n = strip_mol(p)
        total += n
        out.append(fixed)
    with open(dst, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("$$$$".join(out))
    return total

def _selftest_strip():
    """The strip must remove metal bonds, keep every atom, and keep COUNTS honest.

    Checked on both formats, because the two sides of every comparison are in
    different ones. A strip that silently left COUNTS too high would produce a
    file that still parses and an RMSD that is quietly wrong, which is the
    failure mode this whole module exists because of.
    """
    v3 = "\n".join([
        "  Mrv  ", "", "", "  0  0  0     0  0            999 V3000",
        "M  V30 BEGIN CTAB",
        "M  V30 COUNTS 3 2 0 0 0",
        "M  V30 BEGIN ATOM",
        "M  V30 1 Pt 0 0 0 0",
        "M  V30 2 N 2 0 0 0",
        "M  V30 3 C 3 0 0 0",
        "M  V30 END ATOM",
        "M  V30 BEGIN BOND",
        "M  V30 1 1 1 2",
        "M  V30 2 1 2 3",
        "M  V30 END BOND",
        "M  V30 END CTAB", "M  END"])
    out, n = strip_mol(v3)
    assert n == 1, n
    assert _bonds(out) == {frozenset((2, 3))}, _bonds(out)
    assert "COUNTS 3 1" in out, out
    assert len(_atoms(out)) == 3                      # no atom was dropped
    assert strip_mol(out)[1] == 0                     # idempotent

    v2 = "\n".join([
        "name", "", "",
        "  3  2  0  0  0  0  0  0  0  0999 V2000",
        "    0.0000    0.0000    0.0000 Pt  0  0",
        "    2.0000    0.0000    0.0000 N   0  0",
        "    3.0000    0.0000    0.0000 C   0  0",
        "  1  2  1  0", "  2  3  1  0", "M  END"])
    out2, n2 = strip_mol(v2)
    assert n2 == 1, n2
    assert out2.split("\n")[3].startswith("  3  1"), out2.split("\n")[3]
    assert "  2  3  1  0" in out2 and "  1  2  1  0" not in out2
    assert out2.count("Pt") == 1                      # no atom was dropped
    assert strip_mol(out2)[1] == 0                    # idempotent

    # A metal-metal bond must go too (the 5MVB Au-Au artefact).
    mm = "\n".join([
        "name", "", "",
        "  3  2  0  0  0  0  0  0  0  0999 V2000",
        "    0.0000    0.0000    0.0000 Au  0  0",
        "    2.5000    0.0000    0.0000 Au  0  0",
        "    4.0000    0.0000    0.0000 N   0  0",
        "  1  2  1  0", "  2  3  1  0", "M  END"])
    out3, n3_ = strip_mol(mm)
    assert n3_ == 2, n3_
    assert out3.split("\n")[3].startswith("  3  0"), out3.split("\n")[3]
    assert out3.count("Au") == 2

    # A molecule with no metal must come back untouched, byte for byte.
    plain = v2.replace("Pt ", "C  ")
    assert strip_mol(plain) == (plain, 0)
    print("strip self-test ok")


def selftest():
    mol = "\n".join([
        "probe", "  t", "",
        "  0  0  0  0  0  0  0  0  0  0999 V3000",
        "M  V30 BEGIN CTAB",
        "M  V30 COUNTS 3 1 0 0 0",
        "M  V30 BEGIN ATOM",
        "M  V30 1 Ru 0.0 0.0 0.0 0",
        "M  V30 2 N 2.0 0.0 0.0 0",      # 2.0 A: coordinated
        "M  V30 3 N 9.0 0.0 0.0 0",      # 9.0 A: not
        "M  V30 END ATOM",
        "M  V30 BEGIN BOND",
        "M  V30 1 1 2 3",
        "M  V30 END BOND",
        "M  V30 END CTAB", "M  END"])
    fixed, n = repair_mol(mol)
    assert n == 1, "added %d bonds, wanted 1" % n
    assert "M  V30 2 1 1 2" in fixed, fixed
    assert "COUNTS 3 2" in fixed, "counts not updated"
    # the far nitrogen must NOT be bonded
    assert "1 3" not in [l.split("M  V30 ")[-1][4:] for l in fixed.split("\n")
                         if l.startswith("M  V30 2 1")]
    # idempotent: running twice must not double the bonds
    again, n2 = repair_mol(fixed)
    assert n2 == 0, "not idempotent, added %d more" % n2
    print("self-test OK", file=sys.stderr)


if __name__ == "__main__":
    selftest()
    if len(sys.argv) > 2:
        print("added %d bonds" % repair_file(sys.argv[1], sys.argv[2]))
