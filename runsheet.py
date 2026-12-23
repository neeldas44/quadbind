"""Build the one table a Maestro run needs, per entry and per ligand.

Everything measured elsewhere, joined: which tier the entry is, whether the
quadruplex still has its channel cations, how big a Glide box the ligand needs
and where to centre it, what charge LigPrep should end up with, and what RMSD
counts as a hit for that entry.

The charge column is deliberately two columns. For an organic ligand the
deposited SMILES is trustworthy. For a metal complex it is not: the CCD writes
dative metal-nitrogen bonds as charge-separated, so lambda-[Ru(tap2-dppz-CN)]2+
is stored with six [n+] centres and a neutral Ru, and anything that reads the
SMILES literally builds a 6+ ion. Those are flagged for hand setup rather than
silently averaged in.

Run: python runsheet.py
"""
import json
import re
import sys

METALS = ("Ru", "Pt", "Au", "Ir", "Ni", "Cu", "Zn", "Fe", "Co", "Mn",
          "Pd", "Ag", "Tb", "Eu", "Cr", "Rh", "Os")
GLIDE_DEFAULT_LEN = 20.0        # Glide's stock "dock ligands with length <="
DEFAULT_CUT = 2.0               # the usual pose-success threshold, angstrom


def smiles_charge(s):
    plus = sum(int(m.group(1) or 1) for m in re.finditer(r'\[[^\]]*?\+(\d?)\]', s))
    minus = sum(int(m.group(1) or 1) for m in re.finditer(r'\[[^\]]*?-(\d?)\]', s))
    return plus - minus


def has_metal(formula):
    return [m for m in METALS if re.search(r'\b%s\d*\b' % m, formula or "")]


def basic_amine(s):
    """Aliphatic nitrogen Epik is likely to protonate at pH 7.4.

    Deliberately crude: it reads the SMILES with bracket atoms blanked and
    looks for an N bonded to sp3 carbon. It is a prompt to check the state,
    not a pKa prediction, and it is only applied to ligands the CCD stores
    as neutral.
    """
    s = re.sub(r'\[[^\]]*\]', 'X', s)
    return bool(re.search(r'N\(C', s) or re.search(r'CN\d?C', s)
                or re.search(r'NCC', s))


def selftest():
    assert smiles_charge("C[n+]1ccc(cc1)") == 1
    assert smiles_charge("[Au-]([n+]1)([n+]2)[n+]3") == 2
    assert smiles_charge("[Fe+3].[O-]") == 2
    assert smiles_charge("CCO") == 0
    assert has_metal("C27 H29 Ru N O10") == ["Ru"]
    assert not has_metal("C27 H29 N O10")
    # N in an aromatic ring alone must not be called a basic amine.
    assert not basic_amine("c1ccncc1")
    assert basic_amine("CN(C)CC")
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    chem = json.load(open("ligand_chem.json"))
    # Placed ions are recorded as placed, never folded into the deposited
    # count: a reviewer has to be able to see which entries were modified.
    placed = {}
    try:
        for line in open("ions_placed.tsv", encoding="utf-8").readlines()[1:]:
            f = line.rstrip("\n").split("\t")
            placed[f[0]] = int(f[1])
    except FileNotFoundError:
        pass
    spread = {}
    for line in open("ensemble_rmsd.tsv", encoding="utf-8").readlines()[1:]:
        f = line.rstrip("\n").split("\t")
        spread.setdefault((f[0], f[1]), []).append(float(f[9]))
    rows = []
    for line in open("prep_spec.tsv", encoding="utf-8").readlines()[1:]:
        (pdb, tier, method, comp, atoms, chan, other,
         span, box, x, y, z) = line.rstrip("\n").split("\t")
        if comp == "-":
            continue
        c = chem.get(comp, {})
        smi = (c.get("rcsb_chem_comp_descriptor") or {}).get("SMILES", "")
        formula = (c.get("chem_comp") or {}).get("formula", "")
        metal = has_metal(formula)
        q = smiles_charge(smi)
        if metal:
            charge, note = "CHECK", "metal complex: set charge and bonds by hand"
        elif q:
            charge, note = "%+d" % q, ""
        elif basic_amine(smi):
            charge, note = "0?", "neutral in the CCD but has an aliphatic amine"
        else:
            charge, note = "0", ""
        sp = spread.get((pdb, comp))
        if sp:
            worst = max(sp)
            cut = "%.1f" % max(DEFAULT_CUT, round(worst, 1))
            ens = "%.2f" % worst
        else:
            cut, ens = "%.1f" % DEFAULT_CUT, ""
        npl = placed.get(pdb, 0)
        source = ("deposited" if int(chan) else ("placed" if npl else "NONE"))
        flags = []
        if int(chan) == 0 and not npl:
            flags.append("NO_CHANNEL_ION")
        if float(span) > GLIDE_DEFAULT_LEN:
            flags.append("OVERSIZE_LIGAND")
        if metal:
            flags.append("METAL")
        if tier in ("B", "C"):
            flags.append("TIER_" + tier)
        rows.append((pdb, tier, method[:3], comp, atoms, charge, chan, npl,
                     source, other, span, box, x, y, z, cut, ens,
                     ",".join(flags) or "-", note))
    rows.sort(key=lambda r: (r[17] == "-", r[0]))
    with open("maestro_runsheet.tsv", "w", encoding="utf-8", newline="") as fh:
        fh.write("pdb_id\ttier\tmethod\tcomp_id\tlig_atoms\tcharge\t"
                 "ions_deposited\tions_placed\tions_source\tother_ions\t"
                 "lig_span_A\touter_box_A\tgrid_x\tgrid_y\tgrid_z\t"
                 "rmsd_cut_A\tensemble_spread_A\tflags\tnote\n")
        for r in rows:
            fh.write("\t".join(str(v) for v in r) + "\n")
    clean = [r for r in rows if r[17] == "-"]
    print("%d ligand instances over %d entries"
          % (len(rows), len({r[0] for r in rows})))
    print("  ready to dock as deposited : %d instances, %d entries"
          % (len(clean), len({r[0] for r in clean})))
    for src in ("deposited", "placed", "NONE"):
        n = [r for r in rows if r[8] == src]
        print("  ions %-10s        : %3d instances, %3d entries"
              % (src, len(n), len({r[0] for r in n})))
    for f in ("NO_CHANNEL_ION", "OVERSIZE_LIGAND", "METAL", "TIER_B", "TIER_C"):
        n = [r for r in rows if f in r[17]]
        print("  %-16s : %3d instances, %3d entries"
              % (f, len(n), len({r[0] for r in n})))
    return rows


if __name__ == "__main__":
    main()
