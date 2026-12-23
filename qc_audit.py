"""Adversarial audit of the metal repair. Tries to falsify it, not confirm it.

Each check is written to FAIL loudly if the repair corrupted the data, because
a repair that quietly moves atoms or changes which molecule is being compared
would raise every score while looking like a success.
"""
import glob, math, os, sys
from schrodinger import structure

METALS = {"Ru", "Pt", "Au", "Cu", "Ni"}


def check_coords_unmoved():
    """A repair may add bonds and drop hydrogens. It may NOT move a heavy atom.

    If a heavy atom moved, the pose and the answer key are no longer the same
    object and every RMSD computed from them is meaningless.
    """
    import shutil, tempfile
    worst, n = 0.0, 0
    bad = []
    for bak in sorted(glob.glob("prep/lig/*.mae.premetal")):
        live = bak[:-9]
        if not os.path.exists(live):
            continue
        tmp = os.path.join(tempfile.gettempdir(), "qb_audit.mae")
        shutil.copy2(bak, tmp)
        a = next(structure.StructureReader(tmp))
        b = next(structure.StructureReader(live))
        # match heavy atoms in order; the repair never reorders, only appends
        ha = [x for x in a.atom if x.element != "H"]
        hb = [x for x in b.atom if x.element != "H"]
        if len(ha) != len(hb):
            bad.append((os.path.basename(live), "heavy count %d -> %d"
                        % (len(ha), len(hb))))
            continue
        for p, q in zip(ha, hb):
            if p.element != q.element:
                bad.append((os.path.basename(live), "element %s -> %s"
                            % (p.element, q.element)))
                break
            d = math.dist(p.xyz, q.xyz)
            worst = max(worst, d)
        n += 1
        os.unlink(tmp)
    print("  heavy atoms compared across %d repaired ligands" % n)
    print("  largest movement of any heavy atom: %.6f A" % worst)
    for f, why in bad:
        print("    MISMATCH %s: %s" % (f, why))
    assert not bad, "composition changed by the repair"
    assert worst < 1e-4, "the repair MOVED a heavy atom by %.4f A" % worst
    print("  PASS: no heavy atom moved, no composition changed")


def check_coordination_agrees():
    """The pose and the reference must end up with the SAME coordination.

    pose_bonds adds a bond wherever a metal and a donor are within 2.6 A, and
    it does that independently in each file. If a docked pose happens to sit
    with a donor at 2.7 A, or gains a contact the crystal does not have, the
    pose graph and the reference graph differ -- and obrms may then match a
    substructure and report an RMSD that is too LOW. That is the one failure
    mode of this repair that would flatter the results.
    """
    import gzip, re
    def coord_numbers(text):
        """{metal_index: number of bonded non-metal heavy atoms}"""
        atoms, bonds = {}, []
        inb = None
        for l in text.split("\n"):
            s = l.strip()
            if s.endswith("BEGIN ATOM"):
                inb = "a"; continue
            if s.endswith("END ATOM"):
                inb = None; continue
            if s.endswith("BEGIN BOND"):
                inb = "b"; continue
            if s.endswith("END BOND"):
                inb = None; continue
            if inb == "a" and s.startswith("M  V30"):
                f = s.split()
                if len(f) >= 7:
                    atoms[int(f[2])] = f[3]
            elif inb == "b" and s.startswith("M  V30"):
                f = s.split()
                if len(f) >= 6:
                    bonds.append((int(f[4]), int(f[5])))
        out = {}
        for i, el in atoms.items():
            if el in METALS:
                c = 0
                for x, y in bonds:
                    o = y if x == i else (x if y == i else None)
                    if o is not None and atoms.get(o) not in (None, "H") \
                       and atoms.get(o) not in METALS:
                        c += 1
                out[i] = (el, c)
        return out

    import pose_bonds
    arms = {"sp": "glide/dock_sp/%s_lib.sdfgz",
            "xp": "glide/dock_xp/%s_lib.sdfgz",
            "sp_na": "glide/dock_sp_na/%s_lib.sdfgz",
            "xp_na": "glide/dock_xp_na/%s_lib.sdfgz"}
    rows = [l.rstrip("\n").split("\t")
            for l in open("dock/instances.tsv", encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    disagree, checked = [], 0
    for r in rows[1:]:
        inst = r[h["ref_file"]][:-4]
        rp = "prep/ref/%s.sdf" % inst
        if not os.path.exists(rp):
            continue
        rtext = open(rp, encoding="utf-8", errors="replace").read().split("$$$$")[0]
        rc = coord_numbers(rtext)
        if not rc:
            continue
        ref_cns = sorted(v for _, v in rc.values())
        for arm, pat in arms.items():
            p = pat % inst
            if not os.path.exists(p):
                continue
            t = gzip.open(p, "rt", errors="replace").read()
            for k, mol in enumerate(x for x in t.split("$$$$") if x.strip()):
                fixed, _ = pose_bonds.repair_mol(mol)
                pc = coord_numbers(fixed)
                pose_cns = sorted(v for _, v in pc.values())
                checked += 1
                if pose_cns != ref_cns:
                    disagree.append((inst, arm, k + 1, ref_cns, pose_cns))
                break      # the top pose is the one that decides top-1
    print("  compared coordination numbers on %d top poses" % checked)
    print("  disagreements with the reference: %d" % len(disagree))
    for inst, arm, k, a, b in disagree[:15]:
        print("    %-22s %-6s ref=%s pose=%s" % (inst, arm, a, b))
    return disagree


if __name__ == "__main__":
    print("== does the repair move atoms? ==")
    check_coords_unmoved()
    print()
    print("== do pose and reference agree on coordination? ==")
    d = check_coordination_agrees()
    print()
    print("VERDICT: %s" % ("coordination disagreements found, see above"
                           if d else "both checks pass"))
