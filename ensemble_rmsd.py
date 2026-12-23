"""Measure how far the reference pose itself moves inside an NMR ensemble.

A docking run is scored against one deposited pose, and 2 A is the convention
for calling a prediction right. For a solution structure that convention is
borrowed, not derived: the deposition is 10 or 20 models, and if the ligand
already swings 3 A between them then no prediction can be judged to 2 A and
the threshold is measuring the ensemble rather than the docking.

So the receptor is superposed model-to-model and the ligand's own displacement
is read off. Two numbers come back for every ligand: its spread, and the
receptor spread underneath it. The second is the control -- a ligand looks
mobile when the whole structure is loose, and that is a different statement.

No numpy on this machine, so the optimal rotation is Horn's quaternion method
with a Jacobi eigendecomposition. The self-test rotates a known shape and
demands the rotation back, which is what catches a transposed matrix.

Run: python ensemble_rmsd.py
"""
import glob
import math
import os
import sys

NUCLEIC = {"DA", "DC", "DG", "DT", "DU", "DI", "A", "C", "G", "U", "I"}
MIN_MODELS = 2
MIN_FIT_ATOMS = 12
SITE_R = 10.0           # a residue is in the site if any atom is this close


# ---------------------------------------------------------------- geometry

def jacobi(a, sweeps=60):
    """Eigenvalues and eigenvectors of a small symmetric matrix.

    Cyclic Jacobi: rotate away the largest off-diagonal entry until none is
    left. Exact enough for 4x4 and short enough to read.
    """
    n = len(a)
    a = [row[:] for row in a]
    v = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(sweeps):
        off = sum(a[i][j] ** 2 for i in range(n) for j in range(n) if i != j)
        if off < 1e-20:
            break
        for p in range(n - 1):
            for q in range(p + 1, n):
                if abs(a[p][q]) < 1e-18:
                    continue
                theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q])
                t = (1.0 if theta >= 0 else -1.0) / (
                    abs(theta) + math.sqrt(theta * theta + 1.0))
                c = 1.0 / math.sqrt(t * t + 1.0)
                s = t * c
                for k in range(n):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p] = c * akp - s * akq
                    a[k][q] = s * akp + c * akq
                for k in range(n):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k] = c * apk - s * aqk
                    a[q][k] = s * apk + c * aqk
                for k in range(n):
                    vkp, vkq = v[k][p], v[k][q]
                    v[k][p] = c * vkp - s * vkq
                    v[k][q] = s * vkp + c * vkq
    return [a[i][i] for i in range(n)], v


def centroid(pts):
    n = float(len(pts))
    return [sum(p[i] for p in pts) / n for i in range(3)]


def superpose(moving, ref):
    """Rotation and translation putting `moving` onto `ref`, least squares.

    Returns (R, t) with  x' = R x + t,  and never a reflection: the quaternion
    form cannot produce one, which is the reason to prefer it over solving the
    3x3 directly without a determinant check.
    """
    cm, cr = centroid(moving), centroid(ref)
    m = [[p[i] - cm[i] for i in range(3)] for p in moving]
    r = [[p[i] - cr[i] for i in range(3)] for p in ref]
    s = [[sum(m[k][i] * r[k][j] for k in range(len(m))) for j in range(3)]
         for i in range(3)]
    (xx, xy, xz), (yx, yy, yz), (zx, zy, zz) = s
    n = [[xx + yy + zz, yz - zy, zx - xz, xy - yx],
         [yz - zy, xx - yy - zz, xy + yx, zx + xz],
         [zx - xz, xy + yx, -xx + yy - zz, yz + zy],
         [xy - yx, zx + xz, yz + zy, -xx - yy + zz]]
    vals, vecs = jacobi(n)
    k = max(range(4), key=lambda i: vals[i])
    q0, q1, q2, q3 = (vecs[i][k] for i in range(4))
    norm = math.sqrt(q0 * q0 + q1 * q1 + q2 * q2 + q3 * q3)
    q0, q1, q2, q3 = q0 / norm, q1 / norm, q2 / norm, q3 / norm
    rot = [
        [q0*q0 + q1*q1 - q2*q2 - q3*q3, 2*(q1*q2 - q0*q3), 2*(q1*q3 + q0*q2)],
        [2*(q1*q2 + q0*q3), q0*q0 - q1*q1 + q2*q2 - q3*q3, 2*(q2*q3 - q0*q1)],
        [2*(q1*q3 - q0*q2), 2*(q2*q3 + q0*q1), q0*q0 - q1*q1 - q2*q2 + q3*q3]]
    t = [cr[i] - sum(rot[i][j] * cm[j] for j in range(3)) for i in range(3)]
    return rot, t


def apply(rot, t, pts):
    return [[sum(rot[i][j] * p[j] for j in range(3)) + t[i] for i in range(3)]
            for p in pts]


def rmsd(a, b):
    return math.sqrt(sum(sum((a[k][i] - b[k][i]) ** 2 for i in range(3))
                         for k in range(len(a))) / len(a))


# ---------------------------------------------------------------- parsing

def is_nucleic(comp):
    comp = comp.strip().upper()
    return comp in NUCLEIC or (len(comp) == 3 and comp[0] == "D"
                               and comp[1] in "ACGTUI")


def add(model, key, name, x, y, z):
    """Store one atom, keeping the first copy of any repeated atom name.

    Alternate locations repeat a name under a letter. Filtering on altloc "A"
    looked right and was not: 6KN4 deposits its entire daunomycin under altloc
    "D", so that test erased the ligand and the entry vanished from the run
    without an error. Taking the first copy needs no assumption about which
    letters a depositor chose.

    shortcut: this measures ensemble spread, so the other altlocs are dropped
    rather than compared; ligand_quality.py is what flags alternate positions.
    """
    atoms = model.setdefault(key, [])
    if any(a[0] == name for a in atoms):
        return
    atoms.append((name, x, y, z))


def read_pdb(path):
    """{model: {(kind, chain, seq, comp): [(atom, x, y, z)]}}, heavy atoms."""
    models = {}
    cur = 1
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("MODEL"):
            cur = int(line[10:14])
            continue
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        elem = line[76:78].strip().upper()
        name = line[12:16].strip()
        if elem in ("H", "D") or (not elem and name[:1] in "HD"):
            continue
        comp = line[17:20].strip()
        if comp in ("HOH", "DOD"):
            continue
        poly = line.startswith("ATOM  ") or is_nucleic(comp)
        key = ("poly" if poly else "het", line[21], line[22:27].strip(), comp)
        add(models.setdefault(cur, {}), key, name, float(line[30:38]),
            float(line[38:46]), float(line[46:54]))
    return models


def read_cif(path):
    """Same, for entries RCSB no longer publishes in PDB format."""
    models = {}
    cols, inloop = {}, False
    for line in open(path, encoding="utf-8", errors="replace"):
        s = line.strip()
        if s.startswith("_atom_site."):
            cols[s.split(".", 1)[1]] = len(cols)
            inloop = True
            continue
        if not inloop:
            continue
        if not s or s.startswith(("#", "loop_", "_")):
            if cols:
                break
            continue
        f = s.split()
        if len(f) < len(cols):
            continue
        g = lambda k: f[cols[k]] if k in cols else "."
        if g("type_symbol").upper() in ("H", "D"):
            continue
        comp = g("label_comp_id")
        if comp in ("HOH", "DOD"):
            continue
        poly = g("group_PDB") == "ATOM" or is_nucleic(comp)
        key = ("poly" if poly else "het", g("auth_asym_id"),
               g("auth_seq_id"), comp)
        add(models.setdefault(int(g("pdbx_PDB_model_num")), {}), key,
            g("label_atom_id").strip('"'), float(g("Cartn_x")),
            float(g("Cartn_y")), float(g("Cartn_z")))
    return models


def load(entry):
    for ext, fn in ((".pdb", read_pdb), (".cif", read_cif)):
        p = os.path.join("nmr", entry + ext)
        if os.path.exists(p):
            return fn(p)
    return {}


# ---------------------------------------------------------------- measuring

def common(models, pick):
    """Atoms present under the same name in every model, in a fixed order.

    An NMR ensemble should be identical model to model, but a deposition can
    drop an atom from one model; taking the intersection keeps the comparison
    honest instead of silently pairing different atoms.
    """
    keys = [k for k in models[min(models)] if pick(k)]
    order = []
    for k in sorted(keys):
        names = None
        for m in models.values():
            if k not in m:
                names = set()
                break
            s = {a[0] for a in m[k]}
            names = s if names is None else (names & s)
        for nm in sorted(names or ()):
            order.append((k, nm))
    return order


def coords(model, order):
    out = []
    for key, nm in order:
        for a in model.get(key, ()):
            if a[0] == nm:
                out.append(list(a[1:]))
                break
    return out


def site_of(model, ligcoords, pick):
    """The polymer residues forming this ligand's pocket, whole residues only.

    Picking individual atoms by distance would choose a different set in every
    model and quietly compare unlike things; a residue is in or it is out.
    """
    keys = []
    for k, atoms in model.items():
        if not pick(k):
            continue
        for a in atoms:
            if any((a[1] - l[0]) ** 2 + (a[2] - l[1]) ** 2
                   + (a[3] - l[2]) ** 2 < SITE_R ** 2 for l in ligcoords):
                keys.append(k)
                break
    return set(keys)


def measure(entry, wanted):
    """Per-ligand spread across the ensemble, with the receptor as control.

    Measured twice. Globally, superposing the whole nucleic acid, which is what
    a naive run does; and in the pocket, superposing only the residues the
    ligand touches, which is the frame a docking program is actually scored in.
    A long single-stranded overhang wrecks the first and leaves the second
    alone, so the pair separates a mobile ligand from a mobile tail.
    """
    models = load(entry)
    ids = sorted(models)
    if len(ids) < MIN_MODELS:
        return []
    fit = common(models, lambda k: k[0] == "poly")
    if len(fit) < MIN_FIT_ATOMS:
        return []
    ref = coords(models[ids[0]], fit)
    moved = {}
    rec = []
    for mid in ids[1:]:
        cur = coords(models[mid], fit)
        if len(cur) != len(ref):
            continue
        rot, t = superpose(cur, ref)
        moved[mid] = (rot, t)
        rec.append(rmsd(apply(rot, t, cur), ref))
    rows = []
    for comp in wanted:
        for key in [k for k in models[ids[0]]
                    if k[0] == "het" and k[3] == comp]:
            order = common(models, lambda k: k == key)
            if len(order) < 4:
                continue
            lref = coords(models[ids[0]], order)
            site = site_of(models[ids[0]], lref, lambda k: k[0] == "poly")
            sfit = [x for x in fit if x[0] in site]
            sref = coords(models[ids[0]], sfit) if len(sfit) >= MIN_FIT_ATOMS else []
            vals, svals, srec = [], [], []
            for mid, (rot, t) in moved.items():
                lcur = coords(models[mid], order)
                if len(lcur) != len(lref):
                    continue
                vals.append(rmsd(apply(rot, t, lcur), lref))
                if sref:
                    scur = coords(models[mid], sfit)
                    if len(scur) == len(sref):
                        sr, st = superpose(scur, sref)
                        svals.append(rmsd(apply(sr, st, lcur), lref))
                        srec.append(rmsd(apply(sr, st, scur), sref))
            if vals:
                rows.append((entry, comp, key[1] + key[2], len(ids),
                             len(order), len(sfit),
                             sum(vals) / len(vals), max(vals),
                             sum(rec) / len(rec) if rec else 0.0,
                             sum(svals) / len(svals) if svals else -1.0,
                             max(svals) if svals else -1.0,
                             sum(srec) / len(srec) if srec else -1.0))
    return rows


# ---------------------------------------------------------------- self-test

def selftest():
    import random
    random.seed(7)
    pts = [[random.uniform(-9, 9) for _ in range(3)] for _ in range(25)]
    a, b, c = 0.6, -1.1, 0.35
    rx = [[1, 0, 0], [0, math.cos(a), -math.sin(a)], [0, math.sin(a), math.cos(a)]]
    ry = [[math.cos(b), 0, math.sin(b)], [0, 1, 0], [-math.sin(b), 0, math.cos(b)]]
    rz = [[math.cos(c), -math.sin(c), 0], [math.sin(c), math.cos(c), 0], [0, 0, 1]]
    def mul(m, n):
        return [[sum(m[i][k] * n[k][j] for k in range(3)) for j in range(3)]
                for i in range(3)]
    rot = mul(mul(rx, ry), rz)
    shifted = apply(rot, [11.0, -4.0, 2.5], pts)
    # A known rigid motion must be undone exactly.
    r2, t2 = superpose(shifted, pts)
    assert rmsd(apply(r2, t2, shifted), pts) < 1e-6, "rotation not recovered"
    # And the transform must be the inverse, not its transpose by luck.
    r3, t3 = superpose(pts, shifted)
    assert rmsd(apply(r3, t3, pts), shifted) < 1e-6, "inverse direction broken"
    # A reflection cannot be fitted away: the quaternion form forbids it.
    mirror = [[-p[0], p[1], p[2]] for p in pts]
    r4, t4 = superpose(mirror, pts)
    assert rmsd(apply(r4, t4, mirror), pts) > 1.0, "a reflection was fitted"
    # A pure translation needs no rotation.
    moved = [[p[0] + 3, p[1] - 7, p[2] + 1] for p in pts]
    r5, t5 = superpose(moved, pts)
    assert rmsd(apply(r5, t5, moved), pts) < 1e-9
    # Displacing one atom by d raises the RMSD of n atoms by d/sqrt(n).
    bumped = [r[:] for r in pts]
    bumped[0] = [bumped[0][0] + 5.0, bumped[0][1], bumped[0][2]]
    assert abs(rmsd(bumped, pts) - 5.0 / math.sqrt(25)) < 1e-9
    assert is_nucleic("DG") and is_nucleic("A") and not is_nucleic("NMM")
    near = ("poly", "A", "1", "DG")
    far = ("poly", "A", "2", "DG")
    fake = {near: [("C1", 1.0, 0.0, 0.0)], far: [("C1", 80.0, 0.0, 0.0)],
            ("het", "A", "9", "LIG"): [("X", 0.0, 0.0, 0.0)]}
    got = site_of(fake, [[0.0, 0.0, 0.0]], lambda k: k[0] == "poly")
    assert got == {near}, got
    # An alternate location must not duplicate or erase an atom.
    mm = {}
    add(mm, near, "C1", 0.0, 0.0, 0.0)
    add(mm, near, "C1", 9.0, 9.0, 9.0)
    assert mm[near] == [("C1", 0.0, 0.0, 0.0)], mm[near]
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    keep = {}
    for line in open("contacts.tsv", encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if len(f) > 5 and f[5] == "binds_nucleic":
            keep.setdefault(f[0], set()).add(f[1])
    tiers = [l.rstrip("\n").split("\t")
             for l in open("pose_tiers.tsv", encoding="utf-8")][1:]
    rows = []
    skipped = []
    for e, tier in ((r[0], r[1]) for r in tiers):
        if tier != "D" or e not in keep:
            continue
        got = measure(e, keep[e])
        rows.extend(got) if got else skipped.append(e)
    rows.sort(key=lambda r: r[9])
    with open("ensemble_rmsd.tsv", "w", encoding="utf-8", newline="") as fh:
        fh.write("pdb_id\tcomp_id\tinstance\tmodels\tlig_atoms\tsite_atoms\t"
                 "global_mean_A\tglobal_max_A\tglobal_receptor_A\t"
                 "site_mean_A\tsite_max_A\tsite_receptor_A\n")
        for r in rows:
            fh.write("%s\t%s\t%s\t%d\t%d\t%d\t%.2f\t%.2f\t%.2f\t"
                     "%.2f\t%.2f\t%.2f\n" % r)
    print("%d ligand instances across %d ensembles; %d entries had no ensemble"
          % (len(rows), len({r[0] for r in rows}), len(skipped)))
    return rows


if __name__ == "__main__":
    main()
