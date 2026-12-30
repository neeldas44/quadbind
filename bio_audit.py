"""Does anything about the ligand or the binding site predict difficulty?

Section 3.6 shows difficulty follows the quadruplex rather than the ligand,
but it says nothing about WHAT, on either side, makes a complex hard. The
paper reports no ligand property and no binding mode at all, which for this
target class leaves out the two things a reader would ask about first: these
ligands are mostly flat polyaromatics that stack on a terminal tetrad, and
the ones that are not should behave differently.

Descriptors, all from the deposited coordinates and the prepared receptor:

  heavy atoms     size
  planarity       RMS distance of the heavy atoms from their best-fit plane.
                  A flat polyaromatic is near 0; a folded molecule is not.
  rotatable       acyclic single bonds between two non-terminal heavy atoms
  longest span    the ligand's own longest dimension
  radial          distance of the ligand centroid from the channel axis
  axial           its position along that axis, as a fraction of the half
                  height of the G-tetrad stack. Above 1 the ligand sits off
                  the end of the stack; near 0 it sits beside it.
  mode            end-stacked or groove/side, from radial and axial together

Difficulty is the number of the five independent programs recovering a
correct pose, as in 3.6. Every test resamples whole quadruplex sequences,
because 206 instances come from 62 of them.

Run:  python3 bio_audit.py           python3 bio_audit.py --self-test
"""
import collections
import csv
import io
import sys

import numpy as np

INDEP = [("glide", "sp"), ("rxdock", "default"), ("smina", "vina"),
         ("smina", "vinardo"), ("dock6", "d6_eem")]
REPS = 20000
SEED = 11
SUM = []                # derived numbers, written to bio_summary.tsv


def recs(t):
    return [r for r in t.split("$$$$\n") if r.strip()]


def mol(rec):
    """(elements, coords, bonds) from a V3000 record; bonds as (order,a,b)."""
    el, xyz, bonds = [], [], []
    if "M  V30 BEGIN ATOM" not in rec:
        return el, np.zeros((0, 3)), bonds
    for ln in rec.split("M  V30 BEGIN ATOM")[1].split("M  V30 END ATOM")[0].strip().split("\n"):
        f = ln.split()
        if len(f) >= 7 and f[0] == "M":
            el.append(f[3])
            xyz.append([float(f[4]), float(f[5]), float(f[6])])
    if "M  V30 BEGIN BOND" in rec:
        for ln in rec.split("M  V30 BEGIN BOND")[1].split("M  V30 END BOND")[0].strip().split("\n"):
            f = ln.split()
            if len(f) >= 6 and f[0] == "M":
                bonds.append((int(f[3]), int(f[4]), int(f[5])))
    return el, np.array(xyz), bonds


def planarity(pts):
    """RMS distance from the best-fit plane, in angstrom."""
    if len(pts) < 4:
        return 0.0
    c = pts - pts.mean(axis=0)
    # the plane normal is the direction of least variance
    n = np.linalg.svd(c, full_matrices=False)[2][2]
    return float(np.sqrt(np.mean((c @ n) ** 2)))


def rings(n, edges):
    """Atom indices that lie on a cycle, by stripping degree-1 atoms."""
    deg = collections.Counter()
    adj = collections.defaultdict(set)
    for a, b in edges:
        adj[a].add(b); adj[b].add(a); deg[a] += 1; deg[b] += 1
    alive = set(range(1, n + 1))
    changed = True
    while changed:
        changed = False
        for v in list(alive):
            if len(adj[v] & alive) <= 1:
                alive.discard(v); changed = True
    return alive


def rotatable(el, bonds):
    """Acyclic single bonds joining two atoms that each have another heavy
    neighbour. Terminal bonds and ring bonds do not turn anything."""
    heavy = {i + 1 for i, e in enumerate(el) if e != "H"}
    edges = [(a, b) for _o, a, b in bonds if a in heavy and b in heavy]
    inring = rings(len(el), edges)
    deg = collections.Counter()
    for a, b in edges:
        deg[a] += 1; deg[b] += 1
    n = 0
    for o, a, b in bonds:
        if o != 1 or a not in heavy or b not in heavy:
            continue
        if a in inring and b in inring:
            continue
        if deg[a] > 1 and deg[b] > 1:
            n += 1
    return n


def channel(pdb):
    """(unit axis, midpoint, tetrad guanine O6 coords) of the receptor."""
    K, O6 = [], []
    for ln in io.open(pdb, encoding="utf-8"):
        if not ln.startswith(("ATOM", "HETATM")):
            continue
        xyz = [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
        nm, res = ln[12:16].strip(), ln[17:20].strip()
        if res in ("K", "NA", "TL", "SR", "BA") or nm in ("K", "NA", "TL", "SR", "BA"):
            K.append(xyz)
        elif nm == "O6" and res in ("DG", "G", "GUA"):
            O6.append(xyz)
    if len(K) >= 2:
        a = np.array(K[-1]) - np.array(K[0])
        axis = a / np.linalg.norm(a)
        mid = np.array(K).mean(axis=0)
    elif len(O6) >= 8:
        c = np.array(O6) - np.array(O6).mean(axis=0)
        axis = np.linalg.svd(c, full_matrices=False)[2][2]
        mid = np.array(O6).mean(axis=0)
    else:
        return None
    return axis, mid, np.array(O6) if O6 else np.zeros((0, 3))


def tetrad_layers(t, tol=1.2, need=3):
    """Axial positions of the G-tetrad planes, from the O6 projections.

    Grouping by position and keeping only groups of `need` or more is what
    separates a tetrad from a lone flanking guanine. That distinction is the
    whole analysis: in 7X8O a single base sits 5.5 A below the bottom tetrad,
    and measuring the stack to IT puts an end-stacked ligand inside the stack.
    """
    t = np.sort(np.asarray(t, float))
    if len(t) == 0:
        return []
    groups, cur = [], [t[0]]
    for v in t[1:]:
        if v - cur[-1] <= tol:
            cur.append(v)
        else:
            groups.append(cur); cur = [v]
    groups.append(cur)
    return [float(np.mean(g)) for g in groups if len(g) >= need]


def geometry(lig, pdb):
    """(radial, axial, mode, n_layers) for the ligand against the receptor."""
    ch = channel(pdb)
    if ch is None:
        return None
    axis, mid, o6 = ch
    if len(o6) < 4:
        return None
    t = (o6 - mid) @ axis
    layers = tetrad_layers(t)
    if len(layers) < 2:                 # stack not resolved; do not guess
        return None
    lo, hi = min(layers), max(layers)
    c = lig.mean(axis=0) - mid
    ax = float(c @ axis)
    rad = float(np.linalg.norm(c - ax * axis))
    if rad > 8.0:
        mode = "groove or side"
    elif ax > hi + 1.5 or ax < lo - 1.5:
        mode = "end-stacked"
    elif lo - 1.5 <= ax <= hi + 1.5:
        mode = "within the stack"
    else:
        mode = "other"
    return rad, ax, mode, len(layers)


def perm_diff(groups, labels, reps=REPS, seed=SEED):
    """Difference in mean difficulty between two groups, clusters shuffled.

    groups: list of (cluster, group_index, value). The label is permuted at
    the cluster level, so a sequence with several instances moves together.
    """
    rng = np.random.default_rng(seed)
    byc = collections.defaultdict(list)
    for cl, g, v in groups:
        byc[cl].append((g, v))
    keys = list(byc)
    def stat(assign):
        a = [v for k in keys for g, v in byc[k] if assign.get(k, g) == 0]
        b = [v for k in keys for g, v in byc[k] if assign.get(k, g) == 1]
        if not a or not b:
            return 0.0
        return float(np.mean(a) - np.mean(b))
    obs = stat({})
    # a cluster's instances share a label only when they genuinely do; where
    # a cluster spans both groups it is left alone, which is conservative
    pure = {k: byc[k][0][0] for k in keys if len({g for g, _ in byc[k]}) == 1}
    labs = list(pure.values())
    ge = 0
    for _ in range(reps):
        rng.shuffle(labs)
        assign = dict(zip(pure.keys(), labs))
        if abs(stat(assign)) >= abs(obs):
            ge += 1
    return obs, ge / float(reps)


def _selftest():
    flat = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]], float)
    assert planarity(flat) < 1e-9
    # one lifted corner: the best-fit plane tilts to absorb most of it, so
    # the residual is well under the 1 A displacement
    bent = flat.copy(); bent[3, 2] = 1.0
    assert 0.15 < planarity(bent) < 0.25, planarity(bent)
    # alternating up and down cannot be absorbed by tilting
    zig = flat.copy(); zig[[0, 3], 2] = 1.0
    assert planarity(zig) > 0.45, planarity(zig)
    assert planarity(np.zeros((2, 3))) == 0.0
    # a 4-ring plus a tail: ring atoms 1-4, tail 5-6
    edges = [(1, 2), (2, 3), (3, 4), (4, 1), (1, 5), (5, 6)]
    assert rings(6, edges) == {1, 2, 3, 4}, rings(6, edges)
    el = ["C"] * 6
    b = [(1, a, c) for a, c in edges]
    # only 1-5 turns: 4-1 and the rest are ring bonds, 5-6 is terminal
    assert rotatable(el, b) == 1, rotatable(el, b)
    o, p = perm_diff([("s1", 0, 1.0), ("s2", 1, 1.0)], None, reps=50)
    assert o == 0.0 and p == 1.0
    # three tetrads 3.3 A apart plus one lone flanking base 5 A below them:
    # the lone base must not count, or an end-stacked ligand reads as inside
    t = [-8.8] + [-3.3] * 4 + [0.0] * 4 + [3.3] * 4
    assert tetrad_layers(t) == [-3.3, 0.0, 3.3], tetrad_layers(t)
    assert tetrad_layers([]) == []
    assert tetrad_layers([1.0, 1.1]) == []          # two is not a tetrad
    r = rank([5.0, 5.0, 1.0])
    assert list(r) == [1.5, 1.5, 0.0], r            # ties averaged
    assert abs(spearman([1, 2, 3], [3, 2, 1]) + 1.0) < 1e-12
    print("bio_audit self-test ok")


def spearman(x, y):
    rx, ry = rank(x), rank(y)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    d = (np.sqrt((rx ** 2).sum()) * np.sqrt((ry ** 2).sum()))
    return float((rx * ry).sum() / d) if d else 0.0


def rank(v):
    v = np.asarray(v, float)
    o = v.argsort()
    r = np.empty(len(v), float)
    r[o] = np.arange(len(v), dtype=float)
    # average ties, so a descriptor with many equal values is not ordered by
    # the order it happened to be read in
    i = 0
    sv = v[o]
    while i < len(v):
        j = i
        while j + 1 < len(v) and sv[j + 1] == sv[i]:
            j += 1
        if j > i:
            r[o[i:j + 1]] = (i + j) / 2.0
        i = j + 1
    return r


def boot_rho(vals, diff, clusters, reps=REPS, seed=SEED):
    """Spearman rho with a cluster bootstrap interval."""
    by = collections.defaultdict(list)
    for c, v, d in zip(clusters, vals, diff):
        by[c].append((v, d))
    keys = list(by)
    obs = spearman(vals, diff)
    rng = np.random.default_rng(seed)
    out = np.empty(reps)
    for t in range(reps):
        xs = []
        for i in rng.integers(0, len(keys), len(keys)):
            xs.extend(by[keys[i]])
        out[t] = spearman([a for a, _ in xs], [b for _, b in xs])
    lo, hi = np.percentile(out, [2.5, 97.5])
    p = 2 * min((out <= 0).mean(), (out >= 0).mean())
    return obs, lo, hi, min(1.0, p)


def build():
    rs = list(csv.DictReader(io.open("pose_rmsd.tsv", encoding="utf-8"), delimiter="\t"))
    solved = collections.defaultdict(int)
    seen = collections.defaultdict(int)
    for r in rs:
        if (r["program"], r["arm"]) in INDEP and r["hit_best"] in ("0", "1"):
            seen[r["instance"]] += 1
            solved[r["instance"]] += r["hit_best"] == "1"
    seqs = {}
    for r in csv.DictReader(io.open("triage.tsv", encoding="utf-8"), delimiter="\t"):
        raw = (r.get("sequences") or "").strip().upper()
        seqs[(r.get("pdb_id") or "").upper()] = tuple(sorted(
            {x.strip() for x in raw.replace(";", ",").split(",") if x.strip()}))
    out = []
    import os
    for inst in sorted(seen):
        if seen[inst] < len(INDEP):
            continue                     # only instances all five answered
        pdb = inst.split("_")[0]
        rp, rc = "prep/ref/%s.sdf" % inst, "prep/rec/%s.pdb" % pdb
        if not (os.path.exists(rp) and os.path.exists(rc)):
            continue
        el, xyz, bonds = mol(recs(io.open(rp, encoding="utf-8").read())[0])
        if not el:
            continue
        hv = xyz[np.array([e != "H" for e in el])]
        g = geometry(hv, rc)
        if g is None:
            continue
        rad, axd, bmode, nlay = g
        # Longest interatomic distance. The pairwise form is O(n^2) in Python
        # and was capped at 90 heavy atoms with a 0.0 fallback -- but 0.0 is a
        # real value to Spearman, so a big ligand would have been scored as the
        # most compact in the set. Nothing here reaches 75 atoms, so no figure
        # in the paper is affected; the vectorised form removes the trap.
        d = hv[:, None, :] - hv[None, :, :]
        span = float(np.sqrt((d * d).sum(-1)).max())
        out.append({
            "instance": inst, "pdb": pdb,
            "sequence": "|".join(seqs.get(pdb.upper(), (pdb,))),
            "difficulty": solved[inst],
            "heavy": len(hv),
            "planarity": round(planarity(hv), 3),
            "rotatable": rotatable(el, bonds),
            "span": round(span, 2),
            "radial": round(rad, 2),
            "axial": round(axd, 2),
            "tetrads": nlay,
            "mode": bmode,
        })
    cols = ["instance", "pdb", "sequence", "difficulty", "heavy", "planarity",
            "rotatable", "span", "radial", "axial", "tetrads", "mode"]
    with io.open("bio.tsv", "w", encoding="utf-8", newline="\n") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in out:
            w.writerow(r)
    return out


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest(); raise SystemExit
    _selftest()
    rows = build()
    print("  %d instances all five programs answered, with coordinates" % len(rows))
    print()
    cl = [r["sequence"] for r in rows]
    diff = [r["difficulty"] for r in rows]
    print("  Does a ligand property predict how many of five programs solve it?")
    print("  %-12s %8s %8s %22s %8s" % ("descriptor", "median", "rho", "95% CI (clustered)", "p"))
    for key, name in (("heavy", "heavy atoms"), ("planarity", "planarity"),
                      ("rotatable", "rotatable"), ("span", "longest span"),
                      ("radial", "radial dist"), ("axial", "axial dist")):
        v = [float(r[key]) for r in rows]
        rho, lo, hi, p = boot_rho(v, diff, cl)
        SUM.append(("%s_rho" % key, "%.2f" % rho))
        SUM.append(("%s_lo" % key, "%.2f" % lo))
        SUM.append(("%s_hi" % key, "%.2f" % hi))
        SUM.append(("%s_p" % key, "%.3f" % p))
        SUM.append(("%s_median" % key, "%g" % round(float(np.median(v)), 2)))
        print("  %-12s %8.2f %8.2f   [%+5.2f, %+5.2f] %8.3f"
              % (name, float(np.median(v)), rho, lo, hi, p))
    print()
    print("  Are these four descriptors one factor or several?")
    keys = ["heavy", "planarity", "rotatable", "span"]
    V = {k: [float(r[k]) for r in rows] for k in keys}
    print("    %-11s %s" % ("", "  ".join("%9s" % k for k in keys)))
    inter = [spearman(V[a], V[b]) for a in keys for b in keys if a != b
             and "rotatable" not in (a, b)]
    SUM.append(("size_intercorr_lo", "%.2f" % min(inter)))
    SUM.append(("size_intercorr_hi", "%.2f" % max(inter)))
    SUM.append(("rotatable_vs_heavy", "%.2f" % spearman(V["rotatable"], V["heavy"])))
    for a in keys:
        print("    %-11s %s" % (a, "  ".join("%9.2f" % spearman(V[a], V[b])
                                             for b in keys)))
    # partial Spearman: does planarity still track difficulty once size is
    # taken out? Residualise both on ranked heavy-atom count.
    def resid(y, x):
        rx, ry = rank(x), rank(y)
        rx = rx - rx.mean(); ry = ry - ry.mean()
        b = float((rx * ry).sum() / (rx ** 2).sum()) if (rx ** 2).sum() else 0.0
        return ry - b * rx
    for k in ("planarity", "rotatable", "span"):
        pr = spearman(resid(V[k], V["heavy"]), resid(diff, V["heavy"]))
        SUM.append(("%s_partial" % k, "%.2f" % pr))
        print("    %s vs difficulty, size partialled out: rho = %+.2f" % (k, pr))

    print()
    print("  Binding mode")
    bym = collections.Counter(r["mode"] for r in rows)
    for m, n in bym.most_common():
        sel = [r for r in rows if r["mode"] == m]
        print("    %-14s %3d instances, mean difficulty %.2f of 5, "
              "median planarity %.2f A"
              % (m, n, np.mean([r["difficulty"] for r in sel]),
                 np.median([float(r["planarity"]) for r in sel])))
    two = [m for m, _ in bym.most_common(2)]
    if len(two) == 2:
        g = [(r["sequence"], 0 if r["mode"] == two[0] else 1, r["difficulty"])
             for r in rows if r["mode"] in two]
        obs, p = perm_diff(g, None)
        SUM.append(("mode_diff", "%.2f" % obs))
        SUM.append(("mode_p", "%.3f" % p))
        print("    %s minus %s: %+.2f programs, p = %.3f (sequences permuted)"
              % (two[0], two[1], obs, p))
    for m, n in bym.most_common():
        sel = [r for r in rows if r["mode"] == m]
        SUM.append(("mode_%s_n" % m.replace(" ", "_"), n))
        SUM.append(("mode_%s_diff" % m.replace(" ", "_"),
                    "%.2f" % np.mean([r["difficulty"] for r in sel])))
    SUM.append(("n_instances", len(rows)))
    with io.open("bio_summary.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("key\tvalue\n")
        for k, v in SUM:
            fh.write("%s\t%s\n" % (k, v))
    print()
    print("  wrote bio_summary.tsv")
