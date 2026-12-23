"""Split every benchmark entry into the two files a docking run needs.

Glide works inside Maestro, but Smina and RxDock want a receptor file and a
ligand file. The split is not a formality: it decides what the target IS.

Dropped from the receptor: waters, the dockable ligand itself, the nine
crystallisation additives, and cations that are NOT in the channel. Kept:
everything else, which matters because a modified nucleotide is deposited as
HETATM and dropping it would delete part of the strand. So the rule here is an
exclusion list, never an inclusion list.

Added to the receptor: ions_placed/<entry>.pdb where ion_place.py found the
channel cations the depositor never modelled. The unmerged receptor is written
too, so every result can be reported with and without that intervention.

The reference ligand is written from the DEPOSITED coordinates, untouched by
any preparation, because it is the answer key the docked pose is scored
against.

Reads maestro_runsheet.tsv, struct/, ions_placed/. Writes dock/.
Run: python split.py
"""
import os
import sys

import affinity_match
import ensemble_rmsd as E
import prep_spec as P

OUT = "dock"
WATER = ("HOH", "DOD", "WAT")


# Entries that need a decision before Maestro opens, not a recipe.
SPECIAL = {"8GP7": "covalent, exclude from non-covalent docking",
           "8IJC": "covalent, exclude from non-covalent docking",
           "3QCR": "build the biological assembly first",
           "3TVB": "build the biological assembly first",
           "3CCO": "symmetry-completed partner of 3TVB",
           "2MCC": "lambda/delta pair with 2MCO -- do not re-enumerate stereo",
           "2MCO": "lambda/delta pair with 2MCC -- do not re-enumerate stereo",
           "7QVQ": "four ligand positions at 0.25 occupancy each"}


def batch_of(entry, flags):
    """Which prep batch an instance belongs to.

    The order is the order the work should be done in: the uniform recipe
    first so most of the set is finished early, then the ones needing a
    changed setting, then the ones needing a judgement.
    """
    if entry in SPECIAL:
        return "4-special"
    if "METAL" in flags:
        return "3-metal"
    if "NO_CHANNEL_ION" in flags:
        return "4-special"
    if "OVERSIZE_LIGAND" in flags:
        return "2-oversize"
    return "1-routine"


def lig_keys(entry, model, keep):
    """The dockable ligands, by the same rule prep_spec.py uses."""
    return [k for k in model
            if k[0] == "het" and k[3] in keep.get(entry, ())
            and k[3] not in P.CATIONS
            and k[3] not in affinity_match.NONCOGNATE
            and len(model[k]) >= 6]


def channel_ion_keys(model):
    """Cations caged by guanine O6 -- the ones that hold the stack together."""
    o6 = P.o6_atoms(model)
    out = set()
    for key, atoms in model.items():
        if key[3].strip().upper() not in P.CATIONS or len(atoms) > 1:
            continue
        p = atoms[0][1:]
        if sum(1 for o in o6 if P.dist(p, o) <= P.O6_CUT) >= P.CHANNEL_MIN:
            out.add(key)
    return out


def keyof(line):
    return ("het" if line.startswith("HETATM") and
            not E.is_nucleic(line[17:20].strip()) else "poly",
            line[21], line[22:27].strip(), line[17:20].strip())


def first_model_lines(path):
    """Model 1 only, heavy atoms, one altloc per atom, as (key, line) pairs.

    Filtering on altloc "A" is the trap: 6KN4 deposits its whole daunomycin
    under altloc "D", so that test erases the ligand silently. Keeping the
    first copy of each repeated atom name needs no such assumption.
    """
    out, seen, model = [], set(), 0
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("MODEL"):
            model += 1
            if model > 1:
                break
            continue
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        elem, name = line[76:78].strip().upper(), line[12:16].strip()
        if elem in ("H", "D") or (not elem and name[:1] in "HD"):
            continue
        if line[17:20].strip() in WATER:
            continue
        k = keyof(line) + (name,)
        if k in seen:
            continue
        seen.add(k)
        out.append((keyof(line), line.rstrip("\n")))
    return out


def elem_of(name, comp):
    """Element symbol, for records rebuilt from mmCIF where there is no column."""
    c = comp.strip().upper()
    if c in P.CATIONS and len(c) <= 2:
        return c
    return name.strip()[:1]


def cif_lines(entry, model):
    """PDB records rebuilt from a parsed mmCIF, as (key, line) pairs.

    The key carries the true component id and the line does not, because the
    five entries with no legacy PDB are exactly the ones with five-letter CCD
    codes (A1EOV, A1AVT ...) -- codes the PDB residue field cannot hold.
    Writing them and reading them back truncated to three letters is what sent
    these ligands into the receptor instead of the answer key, with no error.
    Anything that must survive the trip is decided from the key, not the text.
    """
    out, n = [], 0
    for key, atoms in sorted(model.items()):
        kind, chain, seq, comp = key
        if len(chain) != 1 or not seq.lstrip("-").isdigit():
            return None               # auth ids that will not fit the columns
        short = comp if len(comp) <= 3 else ("LIG" if kind == "het" else comp[:3])
        for name, x, y, z in atoms:
            n += 1
            out.append((key,
                        "%-6s%5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00"
                        "          %2s" %
                        ("ATOM" if kind == "poly" else "HETATM", n,
                         name, short, chain, int(seq),
                         x, y, z, elem_of(name, comp))))
    return out


def write(path, lines, header=()):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        for h in header:
            fh.write("REMARK   %s\n" % h)
        for l in lines:
            fh.write(l + "\n")
        fh.write("END\n")


def selftest():
    raw = [
        "ATOM      1  P    DG A   1      " + "%8.3f" * 3 % (0, 0, 0) + "  1.00  0.00           P  ",
        "ATOM      2  H1'  DG A   1      " + "%8.3f" * 3 % (1, 0, 0) + "  1.00  0.00           H  ",
        "HETATM    3  O   HOH A 200      " + "%8.3f" * 3 % (2, 0, 0) + "  1.00  0.00           O  ",
        "HETATM    4  C1 DDM2 A 101      " + "%8.3f" * 3 % (3, 0, 0) + "  1.00  0.00           C  ",
        "HETATM    5  C1 EDM2 A 101      " + "%8.3f" * 3 % (9, 9, 9) + "  1.00  0.00           C  ",
        "HETATM    6  K    K  A 300      " + "%8.3f" * 3 % (4, 0, 0) + "  1.00  0.00           K  ",
    ]
    p = os.path.join(OUT, "_selftest.pdb")
    os.makedirs(OUT, exist_ok=True)
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("MODEL        1\n" + "\n".join(raw) +
                 "\nENDMDL\nMODEL        2\n" + raw[0] + "\nENDMDL\n")
    got = [l for _, l in first_model_lines(p)]
    os.remove(p)
    names = [l[12:16].strip() for l in got]
    assert "H1'" not in names, names          # hydrogens gone
    assert "O" not in names, names            # water gone
    assert names.count("C1") == 1, names      # altloc D kept once, E dropped
    assert got[1][16] == "D", got[1]          # and it is the altloc-D copy
    assert len(got) == 3, got                 # model 2 never read
    assert keyof(got[1])[3] == "DM2"
    # A five-letter CCD code must reach the caller through the key: the
    # residue field cannot hold it, and truncation hid five ligands.
    cm = {("het", "A", "1", "A1EOV"): [("C1", 0.0, 0.0, 0.0)]}
    (ck, cl), = cif_lines("X", cm)
    assert ck[3] == "A1EOV" and cl[17:20] == "LIG", (ck, cl)
    assert elem_of("C1", "DM2") == "C" and elem_of("K", "K") == "K"
    assert batch_of("1L1H", "-") == "1-routine"
    assert batch_of("1L1H", "OVERSIZE_LIGAND") == "2-oversize"
    assert batch_of("1L1H", "METAL,OVERSIZE_LIGAND") == "3-metal"
    # a special entry outranks its flags, because it needs a decision
    assert batch_of("8IJC", "METAL") == "4-special"
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    keep = {}
    for line in open("contacts.tsv", encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if len(f) > 5 and f[5] == "binds_nucleic":
            keep.setdefault(f[0], set()).add(f[1])

    entries, geom = [], {}
    rs = [l.rstrip("\n").split("\t")
          for l in open("maestro_runsheet.tsv", encoding="utf-8")]
    ci = {c: i for i, c in enumerate(rs[0])}
    for r in rs[1:]:
        if r[0] not in entries:
            entries.append(r[0])
        # span and cutoff are per entry+component, which is what the run
        # scripts need: the box radius and what counts as a hit.
        geom[(r[0], r[ci["comp_id"]])] = (r[ci["lig_span_A"]],
                                          r[ci["rmsd_cut_A"]],
                                          batch_of(r[0], r[ci["flags"]]))

    for d in ("receptor", "receptor_noions", "ref"):
        os.makedirs(os.path.join(OUT, d), exist_ok=True)

    rows, manual = [], []
    for entry in entries:
        model = P.first_model(entry)
        if not model:
            manual.append((entry, "no structure parsed"))
            continue
        ligs = set(lig_keys(entry, model, keep))
        chan = channel_ion_keys(model)

        pdb = os.path.join("struct", entry + ".pdb")
        if os.path.exists(pdb):
            lines = first_model_lines(pdb)
        else:
            lines = cif_lines(entry, model)
            if lines is None:
                manual.append((entry, "mmCIF auth ids do not fit PDB columns"))
                continue

        rec, refs = [], {}
        for k, l in lines:
            comp = k[3]
            if k in ligs:
                refs.setdefault(k, []).append(l)
            elif comp in affinity_match.NONCOGNATE:
                pass                              # additive, not a target
            elif comp in P.CATIONS and k not in chan:
                pass                              # groove or surface cation
            else:
                rec.append(l)                     # includes modified residues

        placed = os.path.join("ions_placed", entry + ".pdb")
        extra = []
        if os.path.exists(placed):
            extra = [l.rstrip("\n") for l in open(placed, encoding="utf-8")
                     if l.startswith("HETATM")]

        write(os.path.join(OUT, "receptor_noions", entry + ".pdb"), rec,
              ["QuadBind receptor, deposited ions only"])
        write(os.path.join(OUT, "receptor", entry + ".pdb"), rec + extra,
              ["QuadBind receptor",
               "%d deposited channel ions, %d placed by ion_place.py"
               % (len(chan), len(extra))])
        for k, ls in refs.items():
            name = "%s_%s_%s%s.pdb" % (entry, k[3], k[1], k[2])
            write(os.path.join(OUT, "ref", name), ls,
                  ["QuadBind reference ligand, deposited coordinates",
                   "component %s chain %s residue %s" % (k[3], k[1], k[2])])
            span, cut, batch = geom.get((entry, k[3]), ("0.0", "2.0", "1"))
            rows.append((entry, k[3], k[1], k[2], len(ls),
                         len(chan), len(extra), span, cut, batch, name))

    with open(os.path.join(OUT, "instances.tsv"), "w",
              encoding="utf-8", newline="") as fh:
        fh.write("pdb_id\tcomp_id\tchain\tresseq\tatoms\tions_deposited\t"
                 "ions_placed\tlig_span_A\trmsd_cut_A\tbatch\tref_file\n")
        for r in rows:
            fh.write("%s\t%s\t%s\t%s\t%d\t%d\t%d\t%s\t%s\t%s\t%s\n" % r)
    if manual:
        with open(os.path.join(OUT, "manual.txt"), "w", encoding="utf-8") as fh:
            for e, why in manual:
                fh.write("%s\t%s\n" % (e, why))
    print("%d receptors, %d reference ligands, %d manual"
          % (len(set(r[0] for r in rows)), len(rows), len(manual)),
          file=sys.stderr)


if __name__ == "__main__":
    main()
