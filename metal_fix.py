"""Restore metal-ligand bonds, and the charges that depend on them.

Schrodinger's perception misses dative bonds on some of these complexes. Three
separate faults follow from that one cause, documented in QC.md:

  1. With no bond to the metal, the complex is not one molecule but a bare
     metal plus three or four organic fragments. RxDock and the Vina family
     dock a single connected ligand, so they kept the largest piece -- 38% to
     77% of the ligand -- and dropped the rest.
  2. A pyridyl nitrogen that is no longer coordinated looks like a free
     pyridine, so Epik protonates it at pH 7.4. Six lost bonds, six spurious
     protons, +6.
  3. The inflated charge then feeds OPLS4 and the electrostatics.

The repair: add the bond the geometry shows, take the spurious proton back
off, and put the remaining charge on the metal where it belongs.

Target charges are NOT guessed. Five come from this set agreeing with itself
-- the same complex, with the same coordination sphere, perceived correctly in
another instance or another entry. Four come from the depositors' own papers,
cited below. Every value is per ligand file, metals included.

Run:  $SCHRODINGER/run metal_fix.py [--selftest] [--dry-run]
"""
import collections
import math
import os
import shutil
import sys

from schrodinger import structure
from schrodinger.structutils import build

METALS = {"Ru", "Pt", "Au", "Cu", "Ni"}
CUT = 2.60          # a donor bond; the aurophilic Au...Au at 2.8-3.0 is not one

# comp_id -> (total formal charge of the file, why)
TARGET = {
    # from this set agreeing with itself
    "KSB": (+2, "Ru(II)-N6, as 6RNL RKL / 7OTB 0K8 / 2MCC RUL all perceive"),
    "QHL": (+2, "Ru(II)-N6, same sphere as KSB in the same entry"),
    "9F0": (+3, "3x Pt-N4, as 5Z80 9F0 -- the same compound -- perceives"),
    # from the depositors' papers
    "51O": (+3, "dicarbene gold(I), 10.1002/anie.201511999, +1 and 2 cations"),
    "FTQ": (+3, "gold(i) dicarbene, 10.1039/c8dt03607a, +1 and 2 cations"),
    "AUZ": (+2, "Auoxo6, 10.1002/anie.201702135: 2x Au(III), 2 mu-oxo bridges"),
    "5L1": (+0, "Pt(II) with three carbanion donors, 7V3T"),
    # settled 24 Dec 2026: both were recorded in METALS.md and never applied
    "I6K": (+2, "Au(III)-ClN3 square planar, 10.1016/j.ijbiomac.2022.05.033; "
                "C15H9N9 is neutral TPymT, Cl -1, so +3-1. The file carried "
                "Au +1 on a four-coordinate gold, which no Au(I) ever is."),
    "H9C": (+2, "Pt(II)-N4; C24H16N4 is two neutral phenanthrolines, so +2. "
                "8YU3 perceives it, 9B6Z gives the identical graph +0."),
    "EL9": (+1, "cyclometalated-carbene Pt(II), 10.1002/anie.202104624; the "
                "carbanion donor is already -1, so +2-1. Its carbene carbon "
                "was unbonded and carried 2 H: the deposited compound is "
                "C20H15F2N4Pt (544.4), ours was C20H17F2N4Pt."),
}


def metals(st):
    return [a for a in st.atom if a.element in METALS]


def donors(st, m):
    """Atoms close enough to be coordinated, metals excluded."""
    out = []
    for a in st.atom:
        if a.index == m.index or a.element == "H" or a.element in METALS:
            continue
        if math.dist(a.xyz, m.xyz) <= CUT:
            out.append(a)
    return out


def components(st):
    """Number of connected components over heavy atoms."""
    adj = collections.defaultdict(set)
    for b in st.bond:
        adj[b.atom1.index].add(b.atom2.index)
        adj[b.atom2.index].add(b.atom1.index)
    heavy = {a.index for a in st.atom if a.element != "H"}
    seen, n = set(), 0
    for i in heavy:
        if i in seen:
            continue
        n += 1
        stack = [i]
        seen.add(i)
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
    return n


def repair(st, target):
    """Bond the metals to their donors, de-protonate them, re-place charge."""
    added = 0
    bonded_here = set()
    for m in metals(st):
        bonded = {b.index for b in m.bonded_atoms}
        for d in donors(st, m):
            if d.index not in bonded:
                # Zero-order: Schrodinger's own convention for coordination,
                # which OPLS4 types without inventing a covalent bond order.
                st.addBond(m.index, d.index, 0)
                added += 1
                bonded_here.add(d.index)

    # A donor that was protonated because it looked like a free pyridine.
    kill = []
    for m in metals(st):
        for d in donors(st, m):
            if d.element == "N" and d.formal_charge == 1:
                hs = [b for b in d.bonded_atoms if b.element == "H"]
                if hs:
                    kill.append(hs[0].index)
                    d.formal_charge = 0
            elif d.element == "C" and d.index in bonded_here:
                # Same fault on a carbon. With no bond to the metal, 6LNZ's
                # carbene carbon looked like a free CH2 and was saturated:
                # the deposited EL9 is C20H15F2N4Pt (544.4) and ours carried
                # two hydrogens more, both on the atom 2.18 A from the Pt.
                # Only a carbon we had to bond ourselves qualifies, so a
                # correctly perceived Pt-C never loses a hydrogen here.
                # shortcut: strips every H from such a carbon, which is right
                # for a carbene and would be wrong for a real agostic C-H
                # contact; no entry in this set has one -- the scan over all
                # 210 found four unbonded donors, this and three 6XCL V4A
                # carbons that carry no hydrogen at all.
                kill += [b.index for b in d.bonded_atoms if b.element == "H"]
    # A donor shared between two metals is visited twice; deleteAtoms must
    # not be handed the same index twice, and the count we report has to be
    # the number actually removed.
    kill = sorted(set(kill))
    if kill:
        st.deleteAtoms(kill)

    # Whatever charge the complex still owes goes on the metal. Split evenly
    # when there is more than one; a half-charge is not representable, so the
    # remainder lands on the first, which is why the assert below is on the
    # total and not on each metal.
    ms = metals(st)
    rest = sum(a.formal_charge for a in st.atom if a.element not in METALS)
    owed = target - rest
    for a in ms:
        a.formal_charge = 0
    if ms:
        each, extra = divmod(owed, len(ms))
        for i, a in enumerate(ms):
            a.formal_charge = each + (extra if i == 0 else 0)
    return added, len(kill)


def write_v2000(st, path):
    """Write MDL V2000 ourselves, because obabel drops the metal bonds.

    obabel reads our repaired V3000 correctly -- its SMILES shows the gold
    bonded -- but writing V2000 it silently discards every metal-ligand bond,
    turning a 60-bond complex back into 58 bonds and three fragments. RxDock
    0.1.0 reads V2000 only, so the conversion has to happen here instead.

    Coordination is written as order 1: V2000 has no zero-order bond, and a
    dative bond recorded as single is the usual convention. It is connectivity
    RxDock needs, not a claim about bond order.
    """
    atoms = list(st.atom)
    idx = {a.index: i + 1 for i, a in enumerate(atoms)}
    bonds = [(idx[b.atom1.index], idx[b.atom2.index], max(1, int(b.order)))
             for b in st.bond]
    # Line 2 is not free text: columns 21-22 hold the dimensionality code,
    # and RxDock reads it. Without a "3D" there it treats the coordinates as
    # 2D and throws RBT_MODEL_ERROR at MdlFileSource.cxx:75, then reports
    # "all ligands docked without errors" and writes nothing.
    header2 = "%-10s%-10s3D" % ("  QuadBind", "0000000000")
    L = [os.path.basename(path), header2, ""]
    L.append("%3d%3d  0  0  0  0  0  0  0  0999 V2000" % (len(atoms), len(bonds)))
    for a in atoms:
        x, y, z = a.xyz
        L.append("%10.4f%10.4f%10.4f %-3s 0  0  0  0  0  0  0  0  0  0  0  0"
                 % (x, y, z, a.element))
    for i, j, o_ in bonds:
        L.append("%3d%3d%3d  0  0  0  0" % (i, j, o_))
    chg = [(idx[a.index], a.formal_charge) for a in atoms if a.formal_charge]
    for k in range(0, len(chg), 8):
        part = chg[k:k + 8]
        L.append("M  CHG%3d%s" % (len(part),
                 "".join(" %3d %3d" % (i, c) for i, c in part)))
    L += ["M  END", "$$$$", ""]
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(L))


def selftest():
    """A bare metal beside its donors must come out one molecule at target."""
    import tempfile
    rows = [l.rstrip("\n").split("\t")
            for l in open("dock/instances.tsv", encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    probe = None
    for r in rows[1:]:
        if r[1] == "KSB":
            probe = r[h["ref_file"]][:-4]
            break
    assert probe, "no KSB instance to test on"
    # The backup, when there is one: the repair is idempotent, so once it has
    # run the live file is already whole and cannot exercise the fix. Testing
    # against the preserved original keeps the test meaningful on a re-run.
    src = "prep/lig/%s.mae" % probe
    if os.path.exists(src + ".premetal"):
        # Copied to a .mae name first: the reader picks its format from the
        # extension and will not open a file called .mae.premetal.
        import tempfile
        tmp = os.path.join(tempfile.gettempdir(), "qb_premetal_probe.mae")
        shutil.copy2(src + ".premetal", tmp)
        src = tmp
    st = next(structure.StructureReader(src))
    before = components(st)
    assert before > 1, "expected a fragmented test case, got %d" % before
    added, removed = repair(st, TARGET["KSB"][0])
    after = components(st)
    tot = sum(a.formal_charge for a in st.atom)
    assert after == 1, "still %d components after repair" % after
    assert tot == TARGET["KSB"][0], "total %+d, wanted %+d" % (tot, TARGET["KSB"][0])
    assert added >= 6, "only %d bonds added to an octahedral Ru" % added
    # the metal must not be left bare of charge when the ligands are neutral
    assert any(a.formal_charge for a in metals(st)), "metal left uncharged"
    # The V2000 we write must read back as ONE molecule carrying the same
    # charge, which is the whole reason obabel is not writing it.
    import tempfile
    import qc_fragments
    t = os.path.join(tempfile.gettempdir(), "qb_v2000_probe.sdf")
    write_v2000(st, t)
    L = open(t, encoding="utf-8").read().split("\n")
    assert int(L[3][0:3]) == len(list(st.atom)), "atom count mismatch"
    assert int(L[3][3:6]) == len(list(st.bond)), "bond count mismatch"
    assert qc_fragments.components(t)[0] == 1, "written V2000 is fragmented"
    tot_w = 0
    for l in L:
        if l.startswith("M  CHG"):
            f = l.split()
            tot_w += sum(int(f[4 + 2 * k]) for k in range(int(f[2])))
    assert tot_w == tot, "V2000 charge %+d != %+d" % (tot_w, tot)
    os.unlink(t)
    print("self-test OK: %s %d->1 components, %d bonds, %d protons off, %+d"
          % (probe, before, added, removed, tot), file=sys.stderr)


def carbene_selftest():
    """The carbon rule: EL9's carbene must lose exactly its two hydrogens.

    Runs against the preserved original once the repair has been applied, for
    the same reason the KSB test does: afterwards the live file is already
    correct and cannot exercise the fix.
    """
    src = "prep/lig/6LNZ_EL9_A101.mae"
    if not os.path.exists(src):
        return
    if os.path.exists(src + ".premetal"):
        import tempfile
        tmp = os.path.join(tempfile.gettempdir(), "qb_el9_probe.mae")
        shutil.copy2(src + ".premetal", tmp)
        src = tmp
    st = next(structure.StructureReader(src))
    h0 = sum(1 for a in st.atom if a.element == "H")
    if h0 != 17:
        print("self-test SKIPPED: EL9 probe has %d H, not the unrepaired 17"
              % h0, file=sys.stderr)
        return
    added, removed = repair(st, TARGET["EL9"][0])
    h1 = sum(1 for a in st.atom if a.element == "H")
    tot = sum(a.formal_charge for a in st.atom)
    assert added == 1, "expected one missing Pt-C bond, added %d" % added
    assert removed == 2, "expected two spurious protons, removed %d" % removed
    # the deposited compound is C20H15F2N4Pt, 544.4
    assert h1 == 15, "H %d -> %d, wanted 15" % (h0, h1)
    assert tot == 1, "total %+d, wanted +1" % tot
    assert components(st) == 1, "EL9 not one molecule after repair"
    print("self-test OK: EL9 carbene %d->%d H, 1 bond added, %+d"
          % (h0, h1, tot), file=sys.stderr)


def main():
    if "--selftest" in sys.argv:
        selftest()
        return carbene_selftest()
    selftest()
    carbene_selftest()
    dry = "--dry-run" in sys.argv
    rows = [l.rstrip("\n").split("\t")
            for l in open("dock/instances.tsv", encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    done = []
    for r in rows[1:]:
        comp = r[1]
        if comp not in TARGET:
            continue
        inst = r[h["ref_file"]][:-4]
        src = "prep/lig/%s.mae" % inst
        if not os.path.exists(src):
            continue
        st = next(structure.StructureReader(src))
        before, b4 = components(st), sum(a.formal_charge for a in st.atom)
        added, removed = repair(st, TARGET[comp][0])
        after = components(st)
        tot = sum(a.formal_charge for a in st.atom)
        if after != 1:
            print("  !! %s still %d components -- NOT written" % (inst, after))
            continue
        if tot != TARGET[comp][0]:
            print("  !! %s total %+d != target %+d -- NOT written"
                  % (inst, tot, TARGET[comp][0]))
            continue
        if not dry:
            if not os.path.exists(src + ".premetal"):
                shutil.copy2(src, src + ".premetal")
            st.write(src)
            for ext in (".sdf", ".mol2"):
                p = "prep/lig/%s%s" % (inst, ext)
                if os.path.exists(p) and not os.path.exists(p + ".premetal"):
                    shutil.copy2(p, p + ".premetal")
                st.write(p)
            v2 = "prep/lig_v2000/%s.sdf" % inst
            if os.path.exists(v2) and not os.path.exists(v2 + ".premetal"):
                shutil.copy2(v2, v2 + ".premetal")
            write_v2000(st, v2)
        done.append((inst, comp, before, after, b4, tot, added, removed))
    print("%s %d instances" % ("would repair" if dry else "repaired", len(done)))
    print("  %-22s %-5s %-11s %-13s %s"
          % ("instance", "comp", "components", "charge", "bonds/protons"))
    for inst, comp, b, a, c0, c1, ad, rm in done:
        print("  %-22s %-5s %d -> %-6d %+3d -> %+-8d %d / %d"
              % (inst, comp, b, a, c0, c1, ad, rm))


if __name__ == "__main__":
    main()
