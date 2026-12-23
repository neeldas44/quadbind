"""Check what came out of Maestro before anything is docked into it.

126 receptors and 210 ligands prepared by hand will contain mistakes, and the
expensive ones are silent: a receptor that lost its channel ions still looks
right, still docks, and is no longer a quadruplex in any sense the scoring
function can see. Measured on 1L1H, prepwizard -noepik -noimpref keeps all
four K+ -- what it deletes by default is waters -- but the wizard has a
deletion step, the GUI remembers settings between entries, and 126 entries
prepared by hand over several sittings is exactly the situation where one
run differs from the others. A deleted
residue, a ligand left in the receptor, or LigPrep writing six tautomers where
the protocol says one are all the same kind of failure -- the run completes.

Every check compares the prepared file against the deposited file in dock/,
so it needs no record of what you did, only what you produced.

Reads dock/instances.tsv, dock/receptor/, dock/ref/, prep/.
Writes prep_check.tsv. Exit status is non-zero if anything failed.
Run: python check_prep.py
"""
import os
import sys

CATIONS = {"K", "NA", "NH4", "RB", "TL", "CS", "SR", "BA", "MG", "CA"}
REC = os.path.join("prep", "rec")
LIG = os.path.join("prep", "lig")


def pdb_atoms(path):
    """(heavy atom count, hydrogen count, residue-name counts)."""
    heavy = h = 0
    comps = {}
    for line in open(path, encoding="utf-8", errors="replace"):
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        elem = line[76:78].strip().upper()
        name = line[12:16].strip()
        if elem in ("H", "D") or (not elem and name[:1] in "HD"):
            h += 1
            continue
        heavy += 1
        comp = line[17:20].strip()
        comps[comp] = comps.get(comp, 0) + 1
    return heavy, h, comps


def _v3000(lines, i):
    """(heavy, hydrogens, charge, index of the $$$$ line) for one V3000 block."""
    heavy = h = chg = 0
    inatoms = False
    while i < len(lines) and lines[i].strip() != "$$$$":
        t = lines[i].strip()
        if t == "M  V30 BEGIN ATOM":
            inatoms = True
        elif t == "M  V30 END ATOM":
            inatoms = False
        elif inatoms and t.startswith("M  V30 "):
            f = t[7:].split()
            if len(f) >= 5:
                if f[1].upper() in ("H", "D"):
                    h += 1
                else:
                    heavy += 1
                for kv in f[5:]:
                    if kv.startswith("CHG="):
                        chg += int(kv[4:])
        i += 1
    return heavy, h, chg, i


def sdf_mols(path):
    """[(heavy, hydrogens, net formal charge)] -- one tuple per molecule.

    Both V2000 and V3000 are read, because which one you get is the writer's
    choice and not yours: Maestro writes V2000 for small ligands and V3000 for
    anything past 999 atoms or with features V2000 cannot express, and the
    prepared ligands here come out V3000. A parser that knows only V2000 reads
    a V3000 file as zero atoms and reports every ligand as empty, which is
    what it did.

    The charge comes from the M CHG records in V2000 and from the CHG= field
    in V3000, never from the legacy per-atom charge column, which has been
    obsolete since 1992 and which writers disagree about.
    """
    out = []
    lines = open(path, encoding="utf-8", errors="replace").read().splitlines()
    i = 0
    while i < len(lines):
        if i + 3 >= len(lines):
            break
        counts = lines[i + 3]
        if "V3000" in counts:
            heavy, h, chg, j = _v3000(lines, i + 4)
            out.append((heavy, h, chg))
            i = j + 1
            continue
        try:
            n = int(counts[0:3])
        except ValueError:
            break
        heavy = h = chg = 0
        for a in lines[i + 4:i + 4 + n]:
            sym = a[31:34].strip().upper() if len(a) > 31 else ""
            if sym in ("H", "D"):
                h += 1
            else:
                heavy += 1
        j = i + 4 + n
        while j < len(lines) and lines[j].strip() != "$$$$":
            if lines[j].startswith("M  CHG"):
                f = lines[j].split()
                # "M  CHG  2  26   1  31   1": f[2] is the pair COUNT and
                # f[3] is the first ATOM index. Reading f[3] as the count
                # asked for 26 pairs and ran off the end -- it never fired
                # because Schrodinger writes V3000, and only surfaced on
                # openbabel's V2000 output.
                chg += sum(int(f[4 + 2 * k]) for k in range(int(f[2])))
            j += 1
        out.append((heavy, h, chg))
        i = j + 1
    return out


def rows():
    f = open("dock/instances.tsv", encoding="utf-8")
    head = f.readline().rstrip("\n").split("\t")
    ci = {c: i for i, c in enumerate(head)}
    for line in f:
        r = line.rstrip("\n").split("\t")
        yield {c: r[i] for c, i in ci.items()}


def check_receptor(entry, want_ions):
    """Problems with one prepared receptor, as a list of strings."""
    p = os.path.join(REC, entry + ".pdb")
    if not os.path.exists(p) or os.path.getsize(p) == 0:
        return ["missing"], None
    heavy, h, comps = pdb_atoms(p)
    ref_heavy, _, ref_comps = pdb_atoms(os.path.join("dock", "receptor",
                                                     entry + ".pdb"))
    bad = []
    if h == 0:
        bad.append("no hydrogens -- was it prepared?")
    ions = sum(n for c, n in comps.items() if c in CATIONS)
    if ions < want_ions:
        bad.append("channel ions lost: %d of %d left" % (ions, want_ions))
    lost = ref_heavy - heavy
    allowed = _repaired().get(entry, 0)
    if lost > allowed:
        bad.append("%d heavy atoms deleted%s"
                   % (lost, " (%d accounted for by the phosphate repair)"
                      % allowed if allowed else ""))
    elif allowed:
        bad.append("note: %d atoms removed by the documented phosphate repair"
                   % lost)
    return bad, (heavy, h, ions)


def _repaired(_cache={}):
    """Heavy atoms fix_phosphate.py is allowed to have removed per entry.

    Only entries its own audit found to be phosphate-only are credited. The
    audit matches deposited atoms to prepared ones by position, so an entry
    that lost anything else -- 7OTB is short a whole nucleotide, 6PNK an O3'
    and an O5' -- is left failing on purpose rather than waved through by
    being named in a repair script.
    """
    if _cache:
        return _cache.get("d", {})
    d = {}
    f = os.path.join("prep", "phosphate_fix.tsv")
    if os.path.exists(f):
        rows = [l.rstrip("\n").split("\t")
                for l in open(f, encoding="utf-8")]
        for r in rows[1:]:
            if len(r) >= 4 and r[3] == "phosphate only":
                d[r[0]] = int(r[1])
    _cache["d"] = d
    return d


def check_ligand(inst):
    """Problems with one prepared ligand."""
    name = inst["ref_file"][:-4]
    p = os.path.join(LIG, name + ".sdf")
    if not os.path.exists(p) or os.path.getsize(p) == 0:
        return ["missing"], None
    mols = sdf_mols(p)
    bad = []
    if not mols:
        return ["unreadable SDF"], None
    if len(mols) > 1:
        bad.append("%d states -- the protocol says one" % len(mols))
    heavy, h, chg = mols[0]
    want = int(inst["atoms"])
    if heavy != want:
        bad.append("%d heavy atoms, deposited has %d" % (heavy, want))
    if h == 0:
        bad.append("no hydrogens -- LigPrep did not run")
    return bad, (heavy, h, chg)


def selftest():
    import tempfile
    d = tempfile.mkdtemp()
    # A receptor whose ions survived, against a reference that had one.
    ref = os.path.join(d, "ref.pdb")
    open(ref, "w").write(
        "ATOM      1  P    DG A   1       0.000   0.000   0.000  1.00  0.00           P\n"
        "HETATM    2  K    K  Z 901       1.000   0.000   0.000  1.00  0.00           K\n")
    heavy, h, comps = pdb_atoms(ref)
    assert (heavy, h) == (2, 0) and comps["K"] == 1, (heavy, h, comps)
    # Hydrogens are counted apart, never as heavy atoms.
    hp = os.path.join(d, "h.pdb")
    open(hp, "w").write(
        "ATOM      1  P    DG A   1       0.000   0.000   0.000  1.00  0.00           P\n"
        "ATOM      2  H1'  DG A   1       1.000   0.000   0.000  1.00  0.00           H\n")
    assert pdb_atoms(hp)[:2] == (1, 1)

    # Two-atom SDF, one of them hydrogen, with a +1 formal charge.
    sdf = os.path.join(d, "l.sdf")
    open(sdf, "w").write(
        "name\n  x\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n"
        "    0.0000    0.0000    0.0000 N   0  0\n"
        "    1.0000    0.0000    0.0000 H   0  0\n"
        "  1  2  1  0\n"
        "M  CHG  1   1   1\n"
        "M  END\n$$$$\n")
    m = sdf_mols(sdf)
    assert m == [(1, 1, 1)], m
    # Two charged atoms, neither of them atom 1, so the pair COUNT and the
    # first ATOM index differ. The old parser read the atom index as the
    # count and ran off the end; with count=1,atom=1 above both agree, which
    # is exactly why the bug sat here unnoticed.
    two = os.path.join(d, "two.sdf")
    open(two, "w").write(
        "name\n  x\n\n  3  0  0  0  0  0  0  0  0  0999 V2000\n"
        "    0.0000    0.0000    0.0000 N   0  0\n"
        "    1.0000    0.0000    0.0000 N   0  0\n"
        "    2.0000    0.0000    0.0000 C   0  0\n"
        "M  CHG  2   1   1   2   1\n"
        "M  END\n$$$$\n")
    assert sdf_mols(two) == [(3, 0, 2)], sdf_mols(two)
    # Two molecules in one file must be seen as two, which is what catches
    # LigPrep writing every tautomer.
    open(sdf, "a").write(
        "name2\n  x\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n"
        "    0.0000    0.0000    0.0000 C   0  0\n"
        "M  END\n$$$$\n")
    assert len(sdf_mols(sdf)) == 2, sdf_mols(sdf)
    # A V3000 block must read the same as the V2000 one it replaces, or the
    # verifier silently passes every prepared ligand as empty.
    v3 = ["title", "  prog", "", "  0  0  0  0  0  0  0  0  0  0999 V3000",
          "M  V30 BEGIN CTAB", "M  V30 COUNTS 3 2 0 0 1",
          "M  V30 BEGIN ATOM",
          "M  V30 1 N -1.0 0.0 0.0 0 CHG=1",
          "M  V30 2 C 0.0 0.0 0.0 0",
          "M  V30 3 H 1.0 0.0 0.0 0",
          "M  V30 END ATOM", "M  V30 END CTAB", "M  END", "$$$$"]
    hv, hy, cg, j = _v3000(v3, 4)
    assert (hv, hy, cg) == (2, 1, 1), (hv, hy, cg)
    assert v3[j].strip() == "$$$$"
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    if not os.path.isdir(REC):
        sys.exit("no prep/rec -- export the prepared receptors there first")
    insts = list(rows())
    want = {}
    for i in insts:
        want[i["pdb_id"]] = int(i["ions_deposited"]) + int(i["ions_placed"])

    out = [("kind", "id", "status", "detail")]
    nbad = ndone = 0
    for entry in sorted(want):
        bad, _ = check_receptor(entry, want[entry])
        if bad == ["missing"]:
            continue
        ndone += 1
        # A line beginning "note:" records something done on purpose and
        # audited, so it is reported without failing the entry.
        hard = [b for b in bad if not b.startswith("note:")]
        if hard:
            nbad += 1
        out.append(("receptor", entry, "FAIL" if hard else "ok",
                    "; ".join(bad)))
    nlig = nligbad = 0
    for i in insts:
        bad, _ = check_ligand(i)
        if bad == ["missing"]:
            continue
        nlig += 1
        if bad:
            nligbad += 1
        out.append(("ligand", i["ref_file"][:-4], "FAIL" if bad else "ok",
                    "; ".join(bad)))

    with open("prep_check.tsv", "w", encoding="utf-8", newline="") as fh:
        for r in out:
            fh.write("\t".join(r) + "\n")
    print("receptors prepared %d of %d, %d failed" % (ndone, len(want), nbad),
          file=sys.stderr)
    print("ligands   prepared %d of %d, %d failed" % (nlig, len(insts), nligbad),
          file=sys.stderr)
    return 1 if (nbad or nligbad) else 0


if __name__ == "__main__":
    sys.exit(main())
