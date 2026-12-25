"""Write a DOCK/DMS-format molecular surface (.ms) for a prepared receptor.

Why this exists: DOCK 6's sphgen reads a Connolly surface with normals, which
is normally produced by UCSF `dms`. `dms` ships with Chimera, not with the
BSD-licensed DOCK 6 source, and DOCK's own sphere-generation tutorial already
documents an approximate alternative -- Chimera's "Write DMS" tool -- noting
that it "does not exactly duplicate the dms output due to the vertex density
and the atomic radii differences" and that they have "no recommendations
regarding the best settings". So surface-source variation is already inside the
accepted DOCK workflow, and this generator is declared in the paper as one more
such source rather than presented as equivalent to dms.

What it computes is the solvent-accessible surface: points on a sphere of
radius (vdW + probe) around each atom, discarding any point that falls inside
another atom's expanded sphere. The outward radial unit vector is the normal,
which is what sphgen consumes.

    python3 mksurf.py prep/rec/1L1H.pdb out.ms
    python3 mksurf.py --self-test
"""
import math, sys

PROBE = 1.4          # water probe, the dms default
DENSITY = 2.0        # surface points per square angstrom

# Bondi vdW radii, enough for nucleic acids plus the metals in this set.
VDW = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "P": 1.80, "S": 1.80,
       "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "NA": 2.27, "K": 2.75,
       "MG": 1.73, "CA": 2.31, "SR": 2.49, "BA": 2.68, "TL": 1.96,
       "PT": 1.75, "AU": 1.66, "RU": 1.78, "NI": 1.63, "CU": 1.40,
       "ZN": 1.39, "MN": 1.61, "FE": 1.56, "CO": 1.52}
DEFAULT_R = 1.70


def sphere_points(n):
    """n roughly-uniform points on the unit sphere (Fibonacci spiral)."""
    pts = []
    ga = math.pi * (3.0 - math.sqrt(5.0))
    for i in range(n):
        z = 1.0 - 2.0 * (i + 0.5) / n
        r = math.sqrt(max(0.0, 1.0 - z * z))
        th = ga * i
        pts.append((r * math.cos(th), r * math.sin(th), z))
    return pts


def read_pdb(path):
    """ATOM/HETATM records as (resname, resseq, chain, atomname, x, y, z, elem)."""
    out = []
    for line in open(path, encoding="utf-8", errors="replace"):
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        name = line[12:16].strip()
        elem = (line[76:78].strip() or name[:1]).upper()
        if elem == "H" or name.startswith("H"):
            continue                      # dms surfaces are heavy-atom
        try:
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        resseq = line[22:26].strip()
        out.append((line[17:20].strip(), int(resseq) if resseq.lstrip("-").isdigit() else 0,
                    line[21:22] or " ", name, x, y, z, elem))
    return out


def ms_line(res, num, chain, atom, x, y, z, tag, dens=None, nrm=None):
    """One .ms record.

    The authority for this layout is DOCK's own working tutorial rec.ms, which
    the self-test reproduces byte for byte. Deriving the widths from sphgen's
    FORTRAN format statement (a3,i5,a1,1x,a4,f8.3,2f9.3,1x,a3,7x,3f7.3) gave
    the wrong answer twice: there is no separator between the atom-name field
    and the x field, and the residue number and chain together occupy five
    columns, not six.
    """
    if not 0 <= num <= 9999:
        # A 5-digit number overflows the field and shifts the chain letter out
        # of place, silently corrupting every column after it.
        raise ValueError("residue number %d will not fit the 4-column field" % num)
    pre = "%-3.3s%4d%-1.1s%5.5s%8.3f%9.3f%9.3f " % (res, num, chain, atom, x, y, z)
    assert len(pre) == 40, (len(pre), repr(pre))
    if nrm is None:
        return pre + tag
    return pre + "%-3.3s%7.3f%7.3f%7.3f%7.3f" % (tag, dens, nrm[0], nrm[1], nrm[2])


def renumber(atoms):
    """Renumber residues 1..N in order of first appearance.

    Prepared G-quadruplex receptors here are numbered from 1001, and sphgen
    writes its own scratch file (temp3.atc) with a narrower residue field than
    the surface file it reads, so a four-digit number makes it fail with "Bad
    value during integer read" on a file it wrote itself. Sphere placement uses
    only coordinates and normals -- the residue labels are carried along for
    bookkeeping and do not reach the sphere file -- so renumbering is free.
    """
    seen, out = {}, []
    for a in atoms:
        key = (a[2], a[1])
        if key not in seen:
            seen[key] = len(seen) + 1
        out.append((a[0], seen[key]) + a[2:])
    return out


def surface(atoms, probe=PROBE, density=DENSITY):
    """Yield .ms lines: each atom, then its solvent-accessible points."""
    atoms = renumber(atoms)
    exp = [VDW.get(a[7], DEFAULT_R) + probe for a in atoms]
    # Cell list, so the occlusion test is local rather than O(n^2) per point.
    cell = max(exp) * 2.0
    grid = {}
    for i, a in enumerate(atoms):
        key = (int(a[4] // cell), int(a[5] // cell), int(a[6] // cell))
        grid.setdefault(key, []).append(i)

    for i, a in enumerate(atoms):
        res, num, chain, atom, x, y, z, _ = a
        yield ms_line(res, num, chain, atom, x, y, z, "A")
        r = exp[i]
        n = max(12, int(density * 4.0 * math.pi * r * r))
        cx, cy, cz = int(x // cell), int(y // cell), int(z // cell)
        near = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    near.extend(grid.get((cx + dx, cy + dy, cz + dz), ()))
        near = [j for j in near if j != i]
        for ux, uy, uz in sphere_points(n):
            px, py, pz = x + r * ux, y + r * uy, z + r * uz
            buried = False
            for j in near:
                b = atoms[j]
                if (px - b[4]) ** 2 + (py - b[5]) ** 2 + (pz - b[6]) ** 2 < exp[j] ** 2 - 1e-9:
                    buried = True
                    break
            if not buried:
                yield ms_line(res, num, chain, atom, px, py, pz, "SR0",
                              dens=density, nrm=(ux, uy, uz))


def _self_test():
    # The prefix must be exactly 40 characters wide, which is what sphgen's
    # column layout requires; the tag then begins at column 41.
    want = "GLY   1A    N  18.359   26.869   52.955 A"
    got = ms_line("GLY", 1, "A", "N", 18.359, 26.869, 52.955, "A")
    assert got == want, (repr(got), repr(want))
    want2 = ("GLY   1A    N  16.822   28.047   53.058 SR0"
             "  0.185 -0.437  0.318 -0.841")
    got2 = ms_line("GLY", 1, "A", "N", 16.822, 28.047, 53.058, "SR0",
                   0.185, (-0.437, 0.318, -0.841))
    assert got2 == want2, (repr(got2), repr(want2))
    assert len(got) == 41 and len(got2) == 71
    try:
        ms_line("DG", 10000, "A", "N", 1.0, 2.0, 3.0, "A")
    except ValueError:
        pass
    else:
        raise AssertionError("a 5-digit residue number must be refused")
    # Fibonacci points are unit vectors.
    for p in sphere_points(50):
        assert abs(math.sqrt(sum(c * c for c in p)) - 1.0) < 1e-9
    # Two atoms far apart occlude nothing; the same atom twice occludes a lot.
    far = [("DG", 1, "A", "C1", 0.0, 0.0, 0.0, "C"),
           ("DG", 2, "A", "C2", 50.0, 0.0, 0.0, "C")]
    nfar = sum(1 for x in surface(far) if "SR0" in x)
    close = [("DG", 1, "A", "C1", 0.0, 0.0, 0.0, "C"),
             ("DG", 2, "A", "C2", 0.3, 0.0, 0.0, "C")]
    nclose = sum(1 for x in surface(close) if "SR0" in x)
    assert nclose < nfar, (nclose, nfar)
    # Renumbering is by first appearance, per chain, and starts at 1.
    rn = renumber([("DG", 1001, "A", "N", 0.0, 0.0, 0.0, "N"),
                   ("DG", 1001, "A", "C", 0.0, 0.0, 0.0, "C"),
                   ("DA", 1002, "A", "N", 0.0, 0.0, 0.0, "N"),
                   ("DA", 1001, "B", "N", 0.0, 0.0, 0.0, "N")])
    assert [r[1] for r in rn] == [1, 1, 2, 3], [r[1] for r in rn]
    # Four-digit input must survive, because that is the case that broke sphgen.
    assert all(0 <= r[1] <= 9999 for r in rn)
    print("self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _self_test(); raise SystemExit(0)
    _self_test()
    src, dst = sys.argv[1], sys.argv[2]
    atoms = read_pdb(src)
    if not atoms:
        raise SystemExit("no heavy atoms read from %s" % src)
    n = 0
    with open(dst, "w", newline="\n") as fh:
        for line in surface(atoms):
            fh.write(line + "\n")
            n += 1
    print("%s: %d atoms -> %d records" % (dst, len(atoms), n))
