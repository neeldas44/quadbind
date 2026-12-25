"""Rewrite an OpenBabel mol2 into the dialect DOCK 6's read_mol2 accepts.

DOCK 6 ships its own mol2 parser (src/grid/io_mol2.c) which is far stricter
than the format in general use, and OpenBabel's output trips it three ways.
Each was found by reading that parser rather than by guessing:

  1. A blank line before @<TRIPOS>ATOM. The parser reads mol_type and
     charge_type, then takes the next line as status_bits and builds the
     comment from the line after it -- which swallows "@<TRIPOS>ATOM" itself,
     so the subsequent search for that record fails with "Unable to find ATOM
     record".
  2. num_subst of 0 in the counts line while the atom records cite
     substructure 1. The parser requires 0 <= subst_id < total.substs and
     otherwise reports "Improper ATOM record substructure id". It special-cases
     total.substs == 1 by forcing the id to 0, so declaring exactly one
     substructure always parses.
  3. No @<TRIPOS>SUBSTRUCTURE record at all ("No SUBSTRUCTURE record").

Substructure identity plays no part in grid computation or docking -- only
coordinates, atom types and charges do -- so collapsing every atom into one
substructure is free.

    python3 dock6_mol2.py in.mol2 out.mol2 [title]
    python3 dock6_mol2.py --self-test
"""
import sys

ATOM, BOND, SUB = "@<TRIPOS>ATOM", "@<TRIPOS>BOND", "@<TRIPOS>SUBSTRUCTURE"
# Sections OpenBabel emits that DOCK's parser does not expect.
DROP = ("@<TRIPOS>UNITY_ATOM_ATTR",)


def convert(text, title="mol"):
    lines = text.split("\n")
    out, i = [], 0
    # --- MOLECULE block -------------------------------------------------
    while i < len(lines) and not lines[i].startswith("@<TRIPOS>MOLECULE"):
        i += 1
    if i >= len(lines):
        raise ValueError("no @<TRIPOS>MOLECULE record")
    i += 1
    body = [l for l in lines[i:] if True]
    # name, counts, mol_type, charge_type are the four lines we rewrite.
    name_i = i
    counts = lines[i + 1].split()
    if len(counts) < 2:
        raise ValueError("malformed counts line: %r" % lines[i + 1])
    natoms, nbonds = int(counts[0]), int(counts[1])
    mol_type = lines[i + 3 - 1] if len(lines) > i + 2 else "SMALL"
    out.append("@<TRIPOS>MOLECULE")
    out.append(title)
    out.append(" %d %d 1 0 0" % (natoms, nbonds))
    out.append("SMALL")
    out.append("USER_CHARGES")

    # --- walk the rest, keeping ATOM and BOND, dropping unknown sections --
    sec, kept_atoms, kept_bonds = None, [], []
    for line in lines[i:]:
        if line.startswith("@<TRIPOS>"):
            sec = line.strip()
            continue
        if sec == ATOM:
            p = line.split()
            if len(p) >= 9:
                kept_atoms.append((p[0], p[1], p[2], p[3], p[4], p[5], p[8]))
        elif sec == BOND:
            if line.strip():
                kept_bonds.append(line.rstrip())

    if not kept_atoms:
        raise ValueError("no atom records found")

    out.append(ATOM)
    for aid, nm, x, y, z, ty, q in kept_atoms:
        # One substructure for every atom; see note 2 above.
        out.append("%7s %-8s %9.4f %9.4f %9.4f %-6s %3d %-8s %9.4f"
                   % (aid, nm, float(x), float(y), float(z), ty, 1, "RES1", float(q)))
    out.append(BOND)
    out.extend(kept_bonds)
    # The one substructure, rooted at the first atom.
    out.append(SUB)
    out.append("%7d %-8s %7d %-8s" % (1, "RES1", 1, "RESIDUE"))
    # No trailing blank line: a blank line is what broke the parser to begin with.
    return "\n".join(out) + "\n"


SAMPLE = """@<TRIPOS>MOLECULE
/some/path/with spaces.pdb
 2 1 0 0 0
SMALL
GASTEIGER

@<TRIPOS>ATOM
      1  O5'       33.3220    9.5110   35.0060 O.3     1  DA1        -0.6098
      2  C5'       34.1190   10.5440   34.6430 C.3     1  DA1        -0.0653
@<TRIPOS>BOND
     1     1     2    1
@<TRIPOS>UNITY_ATOM_ATTR
1 1
charge -1
"""


def _self_test():
    got = convert(SAMPLE, "rec")
    lines = got.split("\n")
    assert lines[0] == "@<TRIPOS>MOLECULE"
    assert lines[1] == "rec", lines[1]
    assert lines[2] == " 2 1 1 0 0", repr(lines[2])
    # The record that broke the parser must follow charge_type with no blank line.
    assert lines[5] == ATOM, lines[:7]
    assert "" not in lines[:-1], "a blank line survived"
    # Atoms keep coordinates, type and charge, and all cite substructure 1.
    assert lines[6].split()[6] == "1" and lines[6].split()[7] == "RES1"
    assert abs(float(lines[6].split()[8]) + 0.6098) < 1e-9
    assert lines[6].split()[5] == "O.3"
    # UNITY_ATOM_ATTR must be gone, SUBSTRUCTURE must be present exactly once.
    assert "UNITY" not in got
    assert got.count(SUB) == 1
    assert got.rstrip().split("\n")[-1].split()[1] == "RES1"
    # Bonds survive.
    assert "     1     1     2    1" in got
    try:
        convert("nothing here")
    except ValueError:
        pass
    else:
        raise AssertionError("a file with no MOLECULE record must be refused")
    print("self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _self_test(); raise SystemExit(0)
    _self_test()
    src, dst = sys.argv[1], sys.argv[2]
    title = sys.argv[3] if len(sys.argv) > 3 else "mol"
    open(dst, "w", newline="\n").write(
        convert(open(src, encoding="utf-8", errors="replace").read(), title))
    print("%s -> %s" % (src, dst))
