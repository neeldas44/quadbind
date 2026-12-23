"""Delete incomplete phosphate groups that OPLS4 cannot type.

Nine of the 210 grids never built. The cause is not prepwizard and not Glide:
the depositions model a phosphorus with only three bonds -- OP1, OP2 and O5' --
because the residue that should donate O3' is absent (a missing 5' residue, or
a chain break, as in 7OTB where the gap is at residue 7). OPLS4 has no atom
type for three-coordinate neutral phosphorus, so grid generation dies with
`NO MATCH found for atom N` before it reads the ligand at all.

Deleting is the conservative repair even though it removes deposited atoms.
Completing the group would mean inventing an oxygen position; deleting invents
nothing, and matches what prepwizard already did by itself to the other chains
of 6PNK and 7QVQ. Every affected group was measured at 9.3 A or more from its
ligand -- the closest is 6PNK OP1 A1 -- so no binding site is touched.

6PNK needed this twice over: prepwizard had put a hydrogen directly on the
phosphorus, which is not a molecule that exists.

Run:  $SCHRODINGER/run fix_phosphate.py [--selftest]
"""
import sys, os, shutil
from schrodinger import structure
from schrodinger.structutils import build

REC = "prep/rec"
ENTRIES = ["6PNK", "7OTB", "7PNG", "7X8M", "7X8O", "8ABD"]


def incomplete(st):
    """Phosphorus atoms with fewer than four heavy neighbours."""
    return [a for a in st.atom
            if a.element == "P"
            and sum(1 for b in a.bonded_atoms if b.element != "H") < 4]


def doomed_atoms(st):
    """The phosphate atoms to delete, and the O5' left needing a hydrogen.

    A terminal oxygen is one whose only heavy neighbour is this phosphorus.
    O5' has C5' as well, so it survives and becomes a hydroxyl.
    """
    kill, caps = set(), []
    for p in incomplete(st):
        kill.add(p.index)
        for b in p.bonded_atoms:
            if b.element == "H":
                kill.add(b.index)
            elif b.element == "O":
                heavy = [c for c in b.bonded_atoms if c.element != "H"]
                if len(heavy) == 1:
                    kill.add(b.index)
                    kill.update(c.index for c in b.bonded_atoms
                                if c.element == "H")
                else:
                    caps.append(b.index)
    return sorted(kill), caps


def repair(path):
    st = next(structure.StructureReader(path))
    before = st.atom_total
    kill, caps = doomed_atoms(st)
    if not kill:
        return None
    capnames = [(st.atom[i].chain, st.atom[i].resnum) for i in caps]
    st.deleteAtoms(kill)
    # Indices shift after deletion, so find the caps again by chain/resnum.
    again = [a.index for a in st.atom
             if a.pdbname.strip() == "O5'" and (a.chain, a.resnum) in capnames]
    if again:
        build.add_hydrogens(st, atom_list=again)
    assert not incomplete(st), "a three-coordinate phosphorus survived"
    st.write(path)
    return before - st.atom_total, len(caps)


def selftest():
    src = os.path.join(REC, "7X8M.mae")
    tmp = os.path.join(REC, "_selftest.mae")
    shutil.copy(src, tmp)
    try:
        st = next(structure.StructureReader(tmp))
        bad = incomplete(st)
        assert bad, "7X8M should have an incomplete phosphate to find"
        kill, caps = doomed_atoms(st)
        # P + OP1 + OP2 per group, and one O5' kept to cap.
        assert len(kill) == 3 * len(bad), (len(kill), len(bad))
        assert len(caps) == len(bad), (len(caps), len(bad))
        assert repair(tmp) is not None
        st2 = next(structure.StructureReader(tmp))
        assert not incomplete(st2)
    finally:
        os.path.exists(tmp) and os.remove(tmp)
    print("self-test OK")


def main():
    if "--selftest" in sys.argv:
        return selftest()
    if "--ledger" in sys.argv:
        return ledger()
    selftest()
    for e in ENTRIES:
        p = os.path.join(REC, "%s.mae" % e)
        if not os.path.exists(p):
            print("%-6s missing" % e); continue
        r = repair(p)
        print("%-6s %s" % (e, "nothing to do" if r is None
                           else "deleted %d atoms, capped %d O5'" % r))




def ledger():
    """Which deposited atoms are absent from each prepared receptor, and
    whether every one of them is a phosphate atom.

    check_prep.py counts deleted heavy atoms and fails an entry for them,
    which is right: silent atom loss is how a receptor quietly stops being
    the structure it claims to be. This repair deletes atoms on purpose, so
    it owes an account of exactly which, verified rather than asserted. An
    entry only passes here if every missing atom is named P, OP1, OP2 or OP3.
    """
    import csv
    from schrodinger import structure
    rows = []
    for e in ENTRIES:
        dep = "dock/receptor/%s.pdb" % e
        prep = os.path.join(REC, "%s.mae" % e)
        if not (os.path.exists(dep) and os.path.exists(prep)):
            continue
        # Matched by position, not by chain/resnum/name: prepwizard renumbers
        # and recentres, and an identity match reported a channel K+ and a
        # whole nucleotide as deleted when both are present under other
        # labels. 0.35 A is the same cut entry_prep.py uses.
        have = []
        for st in structure.StructureReader(prep):
            for a in st.atom:
                if a.element != "H":
                    have.append(a.xyz)
        missing = []
        for l in open(dep, encoding="utf-8", errors="replace"):
            if not l.startswith(("ATOM", "HETATM")):
                continue
            nm = l[12:16].strip()
            if (l[76:78].strip() or nm[:1]).upper() == "H":
                continue
            # Keep only the first alternate conformation. 7OTB deposits two
            # (164 and 165 atoms) and 6PNK two of 35; prepwizard keeps one,
            # as it should, and counting the other as deleted made it look
            # like a whole guanine had been thrown away.
            if l[16] not in (" ", "A"):
                continue
            try:
                x, y, z = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
            except ValueError:
                continue
            if not any((x - p[0]) ** 2 + (y - p[1]) ** 2 + (z - p[2]) ** 2
                       < 0.1225 for p in have):
                missing.append(nm)
        odd = sorted({m for m in missing if m not in ("P", "OP1", "OP2", "OP3")})
        rows.append([e, len(missing), ";".join(sorted(set(missing))),
                     "phosphate only" if not odd else "ALSO: " + ",".join(odd)])
    with open("prep/phosphate_fix.tsv", "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["pdb_id", "heavy_atoms_removed", "atom_names", "verdict"])
        w.writerows(rows)
    for r in rows:
        print("%-6s %3d removed  %-22s %s" % (r[0], r[1], r[2], r[3]))


if __name__ == "__main__":
    main()
