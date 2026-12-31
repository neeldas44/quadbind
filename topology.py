"""Annotate each benchmark quadruplex's fold, and test whether fold predicts
docking difficulty.

Peer review asked for this and it is the one structural omission that mattered:
the paper positions itself as an expansion past a single parallel quadruplex,
yet records sequences rather than folds. Forty-three of the 123 entries name a
topology in their title and the rest name none, so the set could say all three
classes are present and nothing more.

Topology is derived from coordinates, not from titles. A G-quadruplex's class
is defined by the relative directions of its four G-tracts: all four the same
way is parallel, two up and two down is antiparallel, three against one is
hybrid. That is directly measurable once the tetrads are located:

  1. Find the channel axis and the tetrad planes (bio_audit does this; the
     same code, so a fold and a binding mode cannot disagree about the stack).
  2. Keep the guanines whose O6 sits in a resolved tetrad plane.
  3. Group them into tracts by chain and consecutive residue number.
  4. Each tract's direction is the sign of (last C1' - first C1') along the
     axis. Four tracts, four signs; the split gives the class.

Anything that does not resolve into exactly four tracts with a direction each
is written as `unresolved` and excluded from the per-class rates. We would
rather report a smaller annotated set than guess a fold, which is the same rule
bio_audit applies to the stack.

Also recorded per entry: the number of tetrad layers, molecularity (how many
chains contribute tetrad guanines), the channel cation, and the experimental
method from triage.tsv.

Run:  python3 topology.py              -> topology.tsv, and the rates
      python3 topology.py --self-test

shortcut: syn/anti glycosidic angles are not computed, no DSSR. Tract
direction is the definition the classes are named for and needs no torsion;
a syn/anti profile would be a second, partly redundant line of evidence and
is worth adding if a referee asks for one.
"""
import collections
import csv
import io
import os
import sys

import numpy as np

import bio_audit

OUT = "topology.tsv"
SUMMARY = "topology_summary.tsv"
PERM = []               # (spread, p, clusters), for the summary below
SPLIT = []              # sequences deposited in more than one fold
REPS = 20000
SEED = 11
GUA = ("DG", "G", "GUA")
# Same five independent programs the rest of the difficulty analysis uses.
INDEP = bio_audit.INDEP


def guanines(pdb):
    """[(chain, resseq, O6 xyz, C1' xyz)] for every guanine with both atoms."""
    seen = {}
    for ln in io.open(pdb, encoding="utf-8"):
        if not ln.startswith(("ATOM", "HETATM")):
            continue
        if ln[17:20].strip() not in GUA:
            continue
        nm = ln[12:16].strip()
        if nm not in ("O6", "C1'"):
            continue
        key = (ln[21], int(ln[22:26]))
        xyz = [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
        seen.setdefault(key, {})[nm] = np.array(xyz)
    return [(c, n, d["O6"], d["C1'"])
            for (c, n), d in sorted(seen.items()) if "O6" in d and "C1'" in d]


def tracts(gs, axis, mid, layers, tol=1.2):
    """Tetrad guanines grouped into tracts of consecutive residues.

    A guanine counts as part of the stack when its O6 projects within `tol` of
    a resolved tetrad plane. Flanking and loop guanines fall outside every
    plane and are dropped, which is what keeps a loop G from being read as a
    fifth strand.
    """
    inlayer = []
    for c, n, o6, c1 in gs:
        t = float((o6 - mid) @ axis)
        if any(abs(t - L) <= tol for L in layers):
            inlayer.append((c, n, c1))
    out, cur = [], []
    for g in sorted(inlayer):
        if cur and g[0] == cur[-1][0] and g[1] == cur[-1][1] + 1:
            cur.append(g)
        else:
            if cur:
                out.append(cur)
            cur = [g]
    if cur:
        out.append(cur)
    return out


def classify(tr, axis, nlayers=None, rise=2.0):
    """('parallel'|'antiparallel'|'hybrid'|'unresolved', signs).

    Two guards, both learned from a wrong answer. 6KXZ is titled "HUMAN
    PARALLEL STRANDED" and came out antiparallel: only two of its three tetrad
    planes resolved against a channel axis fixed by just two ions, one tract
    lost a guanine to the tolerance, and the four signs landed 2-2 on
    displacements of 2 to 6 A where a three-guanine tract should rise about
    6.6. So a fold is only reported when

      * every tract holds exactly as many guanines as there are resolved
        tetrad planes -- four complete, equal columns, which is what a
        quadruplex is -- and
      * every tract's rise along the axis is at least `rise` angstrom, so a
        direction is read from a real displacement and not from noise.

    Anything else is unresolved. Taking the axis from the stack's own O6 cloud
    instead was tried and is worse: it loses the layer structure on entries
    that the ion-derived axis handles, so the guard, not a different axis, is
    the fix.
    """
    if len(tr) != 4:
        return "unresolved", []
    if nlayers is not None and any(len(t) != nlayers for t in tr):
        return "unresolved", []
    signs = []
    for t in tr:
        if len(t) < 2:
            return "unresolved", []
        d = float((t[-1][2] - t[0][2]) @ axis)
        if abs(d) < rise:
            return "unresolved", []
        signs.append(1 if d > 0 else -1)
    up = sum(1 for s in signs if s > 0)
    up = max(up, 4 - up)                 # the split, not which way is up
    return {4: "parallel", 3: "hybrid", 2: "antiparallel"}[up], signs


def cation(pdb):
    """The channel cation element, or '' where none is present."""
    for ln in io.open(pdb, encoding="utf-8"):
        if not ln.startswith(("ATOM", "HETATM")):
            continue
        nm, res = ln[12:16].strip(), ln[17:20].strip()
        for ion in ("K", "NA", "TL", "SR", "BA"):
            if res == ion or nm == ion:
                return ion
    return ""


def annotate(pdb_id, path):
    """One row, or None where the stack does not resolve."""
    ch = bio_audit.channel(path)
    if ch is None:
        return None
    axis, mid, o6 = ch
    if len(o6) < 4:
        return None
    layers = bio_audit.tetrad_layers((o6 - mid) @ axis)
    if len(layers) < 2:
        return None
    gs = guanines(path)
    tr = tracts(gs, axis, mid, layers)
    topo, signs = classify(tr, axis, len(layers))
    return {"pdb": pdb_id, "topology": topo, "tetrads": len(layers),
            "tracts": len(tr), "molecularity": len({t[0][0] for t in tr}) or "",
            "tract_lengths": ",".join(str(len(t)) for t in tr),
            "cation": cation(path)}


def difficulty():
    """{instance: how many of the five independent programs solve it}."""
    rs = list(csv.DictReader(io.open("pose_rmsd.tsv", encoding="utf-8"),
                             delimiter="\t"))
    solved, seen = collections.defaultdict(int), collections.defaultdict(int)
    for r in rs:
        if (r["program"], r["arm"]) in INDEP and r["hit_best"] in ("0", "1"):
            seen[r["instance"]] += 1
            solved[r["instance"]] += r["hit_best"] == "1"
    return {i: solved[i] for i in seen if seen[i] == len(INDEP)}


def perm_class(units, reps=REPS, seed=SEED):
    """p for 'fold class explains difficulty', class labels shuffled.

    `units` is {class: [[values of one cluster], ...]}. The label is moved
    between whole clusters, never between instances: every instance of one
    quadruplex sequence shares a fold by construction, so permuting instances
    would count that shared fold as independent evidence and make p far too
    small. Shuffling the labels across clusters asks the right question --
    would a random assignment of folds to quadruplexes separate the means this
    far.

    The statistic is the spread of the class means, largest minus smallest, so
    it assumes nothing about which class should be the hard one.
    """
    keys = sorted(units)
    cells = [u for k in keys for u in units[k]]
    sizes = [len(units[k]) for k in keys]

    def spread(order):
        i, means = 0, []
        for s in sizes:
            vs = [v for j in order[i:i + s] for v in cells[j]]
            means.append(np.mean(vs))
            i += s
        return max(means) - min(means)

    obs = spread(list(range(len(cells))))
    rng = np.random.default_rng(seed)
    ge = sum(1 for _ in range(reps)
             if spread(list(rng.permutation(len(cells)))) >= obs - 1e-12)
    return obs, (ge + 1) / float(reps + 1)


def build():
    diff = difficulty()
    rows, by = [], {}
    for pdb_id in sorted({i.split("_")[0] for i in diff}):
        path = "prep/rec/%s.pdb" % pdb_id
        if not os.path.exists(path):
            continue
        a = annotate(pdb_id, path)
        if a:
            rows.append(a)
            by[pdb_id] = a
    for r in rows:
        insts = [i for i in diff if i.split("_")[0] == r["pdb"]]
        r["instances"] = len(insts)
        r["mean_difficulty"] = ("%.2f" % np.mean([diff[i] for i in insts])
                                if insts else "")
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        cols = ["pdb", "topology", "tetrads", "tracts", "molecularity",
                "tract_lengths", "cation", "instances", "mean_difficulty"]
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    return rows, diff


def _selftest():
    # tetrads stack along +z; four tracts of two, all running the same way
    ax = np.array([0.0, 0.0, 1.0])
    gs, L = [], [0.0, 3.3]
    for s, ch in enumerate("ABCD"):
        for k, z in enumerate(L):
            gs.append((ch, 1 + k, np.array([0.0, 0.0, z]),
                       np.array([float(s), 0.0, z])))
    tr = tracts(gs, ax, np.zeros(3), L)
    assert len(tr) == 4 and all(len(t) == 2 for t in tr), tr
    assert classify(tr, ax, 2)[0] == "parallel", classify(tr, ax, 2)
    # flip two tracts end for end -> antiparallel
    gs2 = [(c, (3 - n) if c in "CD" else n, o, x) for c, n, o, x in gs]
    assert classify(tracts(gs2, ax, np.zeros(3), L), ax, 2)[0] == "antiparallel"
    # flip one -> hybrid
    gs3 = [(c, (3 - n) if c == "D" else n, o, x) for c, n, o, x in gs]
    assert classify(tracts(gs3, ax, np.zeros(3), L), ax, 2)[0] == "hybrid"
    # a loop guanine far off the planes must not become a fifth tract
    gs4 = gs + [("A", 40, np.array([0.0, 0.0, 12.0]), np.array([0.0, 0.0, 12.0]))]
    assert len(tracts(gs4, ax, np.zeros(3), L)) == 4
    # three tracts is not a quadruplex this code will label
    assert classify(tr[:3], ax, 2)[0] == "unresolved"
    # a tract of one has no direction
    assert classify([tr[0], tr[1], tr[2], [tr[3][0]]], ax, 2)[0] == "unresolved"
    # an incomplete column is not a fold this code will name, even when the
    # four signs would agree -- this is the 6KXZ failure
    assert classify([tr[0][:1]] + tr[1:], ax, 2)[0] == "unresolved"
    # nor is a tract whose rise along the axis is noise-sized
    flat = [[(c, n, x * 0.0) for c, n, x in t] for t in tr]
    assert classify(flat, ax, 2)[0] == "unresolved"
    # identical clusters cannot produce a significant spread
    obs, p = perm_class({"a": [[1], [2], [3]], "b": [[1], [2], [3]]},
                        reps=500, seed=1)
    assert obs == 0.0 and p > 0.5, (obs, p)
    # a clean separation must be found, and the unit must be the cluster: the
    # same values split into two clusters instead of six cannot reach 0.05,
    # which is the whole point of clustering
    _, p_fine = perm_class({"a": [[0]] * 6, "b": [[5]] * 6}, reps=2000, seed=1)
    _, p_coarse = perm_class({"a": [[0] * 6], "b": [[5] * 6]}, reps=2000, seed=1)
    assert p_fine < 0.05 < p_coarse, (p_fine, p_coarse)
    print("topology self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest(); raise SystemExit(0)
    _selftest()
    rows, diff = build()
    n = collections.Counter(r["topology"] for r in rows)
    print("  %d entries annotated: %s" % (len(rows), dict(n)))
    print()
    print("  %-14s %7s %10s %10s %14s"
          % ("topology", "entries", "instances", "tetrads", "difficulty"))
    # Cluster by quadruplex sequence, the unit 2.6 uses elsewhere: two entries
    # of one sequence fold the same way, so they are one observation of a fold.
    seqs = {}
    for r in csv.DictReader(io.open("triage.tsv", encoding="utf-8"), delimiter="\t"):
        raw = (r.get("sequences") or "").strip().upper()
        seqs[(r.get("pdb_id") or "").upper()] = tuple(sorted(
            {x.strip() for x in raw.replace(";", ",").split(",") if x.strip()}))
    topo_of = {r["pdb"]: r["topology"] for r in rows}
    groups = collections.defaultdict(list)
    cells = collections.defaultdict(lambda: collections.defaultdict(list))
    for i in diff:
        p = i.split("_")[0]
        if p not in topo_of:
            continue
        groups[topo_of[p]].append(diff[i])
        cells[topo_of[p]][seqs.get(p.upper(), (p,))].append(diff[i])
    # A sequence that appears under two class labels would be a contradiction:
    # report it rather than letting it sit in both.
    owner = {}
    for t, d in cells.items():
        for sq in d:
            owner.setdefault(sq, set()).add(t)
    split = {sq: ts for sq, ts in owner.items() if len(ts) > 1}
    SPLIT[:] = sorted(("/".join(sq), "+".join(sorted(ts)))
                      for sq, ts in split.items())
    for sq, ts in SPLIT:
        print("  NOTE: sequence %s is deposited in more than one fold: %s"
              % (sq, ts))
    for t in ("parallel", "hybrid", "antiparallel", "unresolved"):
        rr = [r for r in rows if r["topology"] == t]
        if not rr:
            continue
        g = groups[t]
        print("  %-14s %7d %10d %10s %9.2f / 5"
              % (t, len(rr), len(g),
                 "%.1f" % np.mean([r["tetrads"] for r in rr]),
                 np.mean(g) if g else float("nan")))
    known = {t: list(cells[t].values()) for t in cells if t != "unresolved"}
    if len(known) > 1:
        obs, p = perm_class(known)
        nunits = sum(len(v) for v in known.values())
        print()
        print("  spread between class means: %.2f programs, p = %.3f"
              % (obs, p))
        print("  (%d permutations of the class labels over %d quadruplex "
              "sequences)" % (REPS, nunits))
        # The same test with each INSTANCE as its own unit. The paper quotes
        # it only to reject it -- every instance of one sequence shares a fold
        # by construction -- so it has to be derived, not remembered.
        flat_units = {t: [[x] for cl in known[t] for x in cl] for t in known}
        _, p_inst = perm_class(flat_units)
        print("  (as instances rather than sequences: p = %.3f -- the wrong "
              "unit, reported only to be rejected)" % p_inst)
        PERM[:] = [obs, p, nunits, p_inst]
    # A summary table, so verify_doc can check the paper against the same
    # numbers without importing numpy, exactly as flips.py does for figure 7.
    import re as _re
    tri = {r["pdb_id"]: (r.get("title") or "")
           for r in csv.DictReader(io.open("triage.tsv", encoding="utf-8"),
                                   delimiter="\t")}

    def stated(ti):
        t = ti.lower()
        if _re.search(r"anti-?parallel", t):
            return "antiparallel"
        if _re.search(r"hybrid|\(3\+1\)", t):
            return "hybrid"
        return "parallel" if "parallel" in t else None

    ag = dis = 0
    for r in rows:
        st = stated(tri.get(r["pdb"], ""))
        if st is None or r["topology"] == "unresolved":
            continue
        if st == r["topology"]:
            ag += 1
        else:
            dis += 1
    print()
    print("  agreement with the %d deposited titles that state a class: "
          "%d agree, %d disagree" % (ag + dis, ag, dis))
    flat = [("entries", len(rows)),
            ("classified", sum(1 for r in rows if r["topology"] != "unresolved")),
            ("unresolved", sum(1 for r in rows if r["topology"] == "unresolved")),
            ("title_checked", ag + dis), ("title_agree", ag),
            ("title_disagree", dis),
            ("split_sequences", len(SPLIT))]
    for t in ("parallel", "hybrid", "antiparallel", "unresolved"):
        flat += [("%s_entries" % t, sum(1 for r in rows if r["topology"] == t)),
                 ("%s_instances" % t, len(groups[t])),
                 ("%s_difficulty" % t,
                  "%.2f" % np.mean(groups[t]) if groups[t] else "")]
    if PERM:
        flat += [("spread", "%.2f" % PERM[0]), ("spread_p", "%.3f" % PERM[1]),
                 ("spread_clusters", PERM[2]),
                 ("spread_p_instance", "%.3f" % PERM[3])]
    with io.open(SUMMARY, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("key\tvalue\n")
        for k, v in flat:
            fh.write("%s\t%s\n" % (k, v))
    print()
    print("  wrote %s and %s" % (OUT, SUMMARY))
