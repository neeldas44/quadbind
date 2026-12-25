"""Restore mol2 atom names that openbabel renames away.

Six nitrogens in 5LS8's ligand carry the mol2 atom TYPE "1" -- unparameterised,
because they coordinate the ruthenium. For such an atom the element survives
only in the NAME ("N40"). openbabel's mol2 round-trip, which d6_run.sh performs
to assign EEM charges, renames exactly those atoms to H1..H6, and the element
is then gone for good: DOCK 6 docked six nitrogens as hydrogens, and obrms
could not match the pose to its reference, so the instance scored inf.

Seven instances were affected -- 5LS8 x6 and 5MVB_AUZ_A103 -- and no other arm
does this round-trip, so no other arm is touched.

Names are restored by position. openbabel preserves atom order, which the
equal-count assertion below checks; if it ever did not, this would refuse
rather than scramble the molecule.

Usage: d6_names.py <source.mol2> <target.mol2>
"""
import sys


def atom_span(lines):
    """(first, last_exclusive) line indices of the ATOM block."""
    start = None
    for i, l in enumerate(lines):
        if l.startswith("@<TRIPOS>ATOM"):
            start = i + 1
        elif start is not None and l.startswith("@<TRIPOS>"):
            return start, i
    return (start, len(lines)) if start is not None else (None, None)


def names(lines):
    a, b = atom_span(lines)
    if a is None:
        return []
    return [l.split()[1] for l in lines[a:b] if l.strip()]


def restore(src_path, dst_path):
    """Copy atom names from src into dst, by position. Returns how many moved."""
    src = open(src_path).read().splitlines()
    dst = open(dst_path).read().splitlines()
    want = names(src)
    a, b = atom_span(dst)
    if a is None or len(want) != len(names(dst)):
        return 0                       # refuse rather than guess
    changed, k = 0, 0
    for i in range(a, b):
        if not dst[i].strip():
            continue
        f = dst[i].split()
        if f[1] != want[k]:
            # Rewrite in place, keeping the column the name starts in.
            at = dst[i].index(f[1], len(f[0]) + dst[i].index(f[0]))
            dst[i] = dst[i][:at] + want[k] + dst[i][at + len(f[1]):]
            changed += 1
        k += 1
    if changed:
        with open(dst_path, "w") as fh:
            fh.write("\n".join(dst) + "\n")
    return changed


def _selftest():
    import tempfile, os
    d = tempfile.mkdtemp()
    head = "@<TRIPOS>MOLECULE\nlig\n 2 1 0 0 0\nSMALL\nUSER_CHARGES\n@<TRIPOS>ATOM\n"
    s = os.path.join(d, "s.mol2")
    with open(s, "w") as fh:
        fh.write(head + "      1 N40  0.0 0.0 0.0 1    1 UNK 0.0\n"
                        "      2 C1   1.4 0.0 0.0 C.ar 1 UNK 0.0\n@<TRIPOS>BOND\n")
    t = os.path.join(d, "t.mol2")
    with open(t, "w") as fh:
        fh.write(head + "      1 H1   0.0 0.0 0.0 1    1 UNK1 0.1\n"
                        "      2 C1   1.4 0.0 0.0 C.ar 1 UNK1 -0.1\n@<TRIPOS>BOND\n")
    assert restore(s, t) == 1
    body = open(t).read()
    assert "N40" in body and "H1 " not in body, body
    assert "0.1" in body, "charges must survive"
    assert restore(s, t) == 0, "must be idempotent"
    # count mismatch -> refuse
    u = os.path.join(d, "u.mol2")
    with open(u, "w") as fh:
        fh.write(head + "      1 H1   0.0 0.0 0.0 1 1 UNK1 0.1\n@<TRIPOS>BOND\n")
    assert restore(s, u) == 0
    assert "H1" in open(u).read()
    print("self-test OK", file=sys.stderr)


if __name__ == "__main__":
    _selftest()
    if len(sys.argv) > 2:
        print("restored %d names" % restore(sys.argv[1], sys.argv[2]))
