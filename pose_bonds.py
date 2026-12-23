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
