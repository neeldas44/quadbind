"""Assign Lambda/Delta to a tris-chelate metal complex from its coordinates.

PDB entries 2MCC and 2MCO hold the two diastereomers of the same dinuclear
ruthenium complex, and their deposition titles are identical, so nothing in the
metadata says which is which. The affinities differ 40-fold, so guessing is
worse than leaving the entry out.

The handedness is read from the geometry: the six donor atoms of a tris-chelate
form two opposite triangular faces, each holding one donor from each chelate,
and the sense of twist between the faces is the Lambda/Delta label.

The sign convention is not assumed. It is calibrated on two PDB components whose
names state their handedness -- KSB is lambda-[Ru(tap2-dppz-CN)]2+ and QHL is
the delta isomer -- and only then applied to the unknowns.

Run: python chirality.py [COMP_ID ...]
"""
import itertools
import math
import os
import sys
import urllib.request

CCD = "https://files.rcsb.org/ligands/download/%s.cif"
CACHE = "ccd"
METALS = {"RU", "FE", "OS", "CO", "NI", "ZN", "CR", "RH", "IR"}
BOND_MAX = 2.6          # metal-donor bond, angstrom
CHELATE_PATH = 4        # donors of one chelate are within this many bonds


def fetch(comp_id):
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, comp_id + ".cif")
    if not os.path.exists(path):
        with urllib.request.urlopen(CCD % comp_id, timeout=120) as r:
            open(path, "wb").write(r.read())
    return open(path, encoding="utf-8", errors="replace").read()


def _loop(text, prefix):
    """Rows of the loop_ whose tags start with `prefix`, as dicts."""
    lines = text.splitlines()
    tags, rows, in_loop = [], [], False
    for i, line in enumerate(lines):
        s = line.strip()
        if s.startswith(prefix):
            if not in_loop:
                in_loop, tags, rows = True, [], []
            tags.append(s.split()[0][len(prefix):])
        elif in_loop:
            if not s or s.startswith("#") or s.startswith("_"):
                if rows or s.startswith("#") or s.startswith("_"):
                    break
                continue
            rows.append(s)
    out = []
    for r in rows:
        f = _split(r)
        if len(f) == len(tags):
            out.append(dict(zip(tags, f)))
    return out


def _split(line):
    """CIF row split that keeps quoted fields together."""
    out, cur, q = [], "", None
    for ch in line:
        if q:
            if ch == q:
                q = None
            else:
                cur += ch
        elif ch in "\"'":
            q = ch
        elif ch.isspace():
            if cur:
                out.append(cur)
                cur = ""
        else:
            cur += ch
    if cur:
        out.append(cur)
    return out


def atoms_and_bonds(text):
    """(atom_id -> (element, xyz)), and the bond list, from a CCD entry."""
    pos, elem = {}, {}
    for a in _loop(text, "_chem_comp_atom."):
        aid = a["atom_id"]
        elem[aid] = a["type_symbol"].upper()
        xyz = None
        for kx, ky, kz in (("model_Cartn_x", "model_Cartn_y", "model_Cartn_z"),
                           ("pdbx_model_Cartn_x_ideal", "pdbx_model_Cartn_y_ideal",
                            "pdbx_model_Cartn_z_ideal")):
            try:
                cand = (float(a[kx]), float(a[ky]), float(a[kz]))
            except (KeyError, ValueError):
                continue
            if any(abs(v) > 1e-6 for v in cand):
                xyz = cand
                break
        if xyz:
            pos[aid] = xyz
    bonds = [(b["atom_id_1"], b["atom_id_2"])
             for b in _loop(text, "_chem_comp_bond.")]
    return elem, pos, bonds


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def scale(a, k):
    return (a[0] * k, a[1] * k, a[2] * k)


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def norm(a):
    n = math.sqrt(dot(a, a))
    return scale(a, 1.0 / n) if n else a


def dist(a, b):
    return math.sqrt(dot(sub(a, b), sub(a, b)))


def hops(bonds, start, limit):
    """Atoms reachable from `start` within `limit` bonds."""
    adj = {}
    for x, y in bonds:
        adj.setdefault(x, set()).add(y)
        adj.setdefault(y, set()).add(x)
    seen, frontier = {start: 0}, [start]
    for d in range(1, limit + 1):
        nxt = []
        for a in frontier:
            for b in adj.get(a, ()):
                if b not in seen:
                    seen[b] = d
                    nxt.append(b)
        frontier = nxt
    return seen


def centres(elem, pos, bonds):
    """Every metal with exactly six donors, as (metal, [donor ids])."""
    out = []
    for m, e in elem.items():
        if e not in METALS or m not in pos:
            continue
        donors = [a for a in pos
                  if a != m and elem[a] not in ("C", "H")
                  and dist(pos[a], pos[m]) <= BOND_MAX]
        if len(donors) == 6:
            out.append((m, donors))
    return out


def chelates(donors, bonds, metal):
    """Pair the six donors into three chelate rings, ignoring the metal."""
    without = [(x, y) for x, y in bonds if metal not in (x, y)]
    pairs, used = [], set()
    for a in donors:
        if a in used:
            continue
        reach = hops(without, a, CHELATE_PATH)
        for b in donors:
            if b != a and b not in used and b in reach:
                pairs.append((a, b))
                used.update((a, b))
                break
    return pairs if len(pairs) == 3 else []


def handedness(pos, metal, pairs):
    """Signed twist between the two donor faces: positive is one hand.

    Each chelate puts one donor in each face; the split is the one that keeps
    each face's three donors closest together.
    """
    m = pos[metal]
    best, split = None, None
    for flips in itertools.product((0, 1), repeat=3):
        fa = [pairs[i][f] for i, f in enumerate(flips)]
        fb = [pairs[i][1 - f] for i, f in enumerate(flips)]
        spread = (sum(dist(pos[x], pos[y]) for x, y in itertools.combinations(fa, 2))
                  + sum(dist(pos[x], pos[y]) for x, y in itertools.combinations(fb, 2)))
        if best is None or spread < best:
            best, split = spread, (fa, fb)
    fa, fb = split
    ca = scale(add(add(pos[fa[0]], pos[fa[1]]), pos[fa[2]]), 1 / 3.0)
    cb = scale(add(add(pos[fb[0]], pos[fb[1]]), pos[fb[2]]), 1 / 3.0)
    axis = norm(sub(cb, ca))
    total = 0.0
    for i in range(3):
        va = sub(pos[fa[i]], m)
        vb = sub(pos[fb[i]], m)
        va = norm(sub(va, scale(axis, dot(va, axis))))
        vb = norm(sub(vb, scale(axis, dot(vb, axis))))
        ang = math.degrees(math.atan2(dot(cross(va, vb), axis), dot(va, vb)))
        total += ang
    return total / 3.0


def analyse(comp_id):
    elem, pos, bonds = atoms_and_bonds(fetch(comp_id))
    out = []
    for metal, donors in centres(elem, pos, bonds):
        pairs = chelates(donors, bonds, metal)
        if not pairs:
            out.append((metal, None))
            continue
        out.append((metal, handedness(pos, metal, pairs)))
    return out


def selftest():
    assert _split("A 'two words' B") == ["A", "two words", "B"]
    assert abs(dist((0, 0, 0), (3, 4, 0)) - 5) < 1e-9
    # A right-handed twist about +z must come out positive.
    m = (0.0, 0.0, 0.0)
    pos = {"M": m,
           "a1": (1.0, 0.0, -0.5), "b1": (0.5, 0.866, 0.5),
           "a2": (-0.5, 0.866, -0.5), "b2": (-1.0, 0.0, 0.5),
           "a3": (-0.5, -0.866, -0.5), "b3": (0.5, -0.866, 0.5)}
    tw = handedness(pos, "M", [("a1", "b1"), ("a2", "b2"), ("a3", "b3")])
    assert tw > 0, tw
    # Mirror it and the sign must flip.
    mir = {k: (v[0], -v[1], v[2]) for k, v in pos.items()}
    assert handedness(mir, "M", [("a1", "b1"), ("a2", "b2"), ("a3", "b3")]) < 0
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    ids = sys.argv[1:] or ["KSB", "QHL", "2FJ", "RUL"]
    for c in ids:
        res = analyse(c)
        if not res:
            print("%-5s no six-coordinate metal centre found" % c)
        for metal, tw in res:
            print("%-5s %-4s twist = %s" % (
                c, metal, "undetermined" if tw is None else "%+7.1f deg" % tw))


if __name__ == "__main__":
    main()
