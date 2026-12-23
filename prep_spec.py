"""Work out, per entry, the numbers a Maestro run has to be told.

Grid placement, box size and -- the one that decides whether the run means
anything -- whether the quadruplex still has the cations that hold it together.
A G-tetrad stack is only stable because K+ sits between the tetrads coordinated
by eight guanine O6 atoms. Prepare the structure without them and Glide docks
into a channel lined with eight unbalanced carbonyl oxygens, which is not the
target. Many NMR depositions never modelled the ion at all, so this has to be
measured rather than assumed.

A cation is called a channel ion when guanine O6 atoms surround it; anything
else is sitting in a groove or on the surface and is not structural.

Reads pose_tiers.tsv, contacts.tsv, struct/. Writes prep_spec.tsv.
Run: python prep_spec.py
"""
import math
import os
import sys

import affinity_match
import ensemble_rmsd as E

CATIONS = {"K", "NA", "NH4", "RB", "TL", "CS", "SR", "BA", "MG", "CA"}
O6_CUT = 3.5            # guanine O6 to channel cation, angstrom
CHANNEL_MIN = 4         # that many O6 neighbours means it is in the channel
PAD = 6.0               # outer box margin beyond the ligand, each side


def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def first_model(entry):
    for ext, fn in ((".pdb", E.read_pdb), (".cif", E.read_cif)):
        p = os.path.join("struct", entry + ext)
        if os.path.exists(p):
            m = fn(p)
            return m[min(m)] if m else {}
    return {}


def o6_atoms(model):
    """Every guanine O6 -- the atoms that cage a channel cation."""
    out = []
    for key, atoms in model.items():
        if key[3].strip().upper() not in ("DG", "G"):
            continue
        for a in atoms:
            if a[0] == "O6":
                out.append(a[1:])
    return out


def classify_ions(model):
    """Split the cations into channel and everything else."""
    o6 = o6_atoms(model)
    chan, other = [], []
    for key, atoms in model.items():
        comp = key[3].strip().upper()
        if comp not in CATIONS or len(atoms) > 1:
            continue
        p = atoms[0][1:]
        n = sum(1 for o in o6 if dist(p, o) <= O6_CUT)
        (chan if n >= CHANNEL_MIN else other).append((comp, n))
    return chan, other


def span(pts):
    """Longest distance across the ligand -- what Glide's box must hold."""
    best = 0.0
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            d = dist(pts[i], pts[j])
            if d > best:
                best = d
    return best


def selftest():
    # A cation caged by four O6 is in the channel; one with a single
    # neighbour is on the surface, however close that one contact is.
    g = lambda n: {("poly", "A", str(i), "DG"): [("O6", 0.0, 0.0, 3.0 if i < n else 40.0)]
                   for i in range(8)}
    model = dict(g(4))
    model[("het", "A", "99", "K")] = [("K", 0.0, 0.0, 0.0)]
    chan, other = classify_ions(model)
    assert len(chan) == 1 and not other, (chan, other)
    model2 = dict(g(1))
    model2[("het", "A", "99", "K")] = [("K", 0.0, 0.0, 0.0)]
    chan2, other2 = classify_ions(model2)
    assert not chan2 and len(other2) == 1, (chan2, other2)
    # The longest distance need not involve the first atom.
    assert abs(span([[0, 0, 0], [3, 4, 0], [1, 1, 0]]) - 5.0) < 1e-9
    assert abs(span([[1, 1, 0], [0, 0, 0], [3, 4, 0]]) - 5.0) < 1e-9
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
    tc = [l.rstrip("\n").split("\t")
          for l in open("triage_checked.tsv", encoding="utf-8")]
    ci = {c: i for i, c in enumerate(tc[0])}
    meth = {r[ci["pdb_id"]]: r[ci["method"]] for r in tc[1:]}

    rows = []
    for r in tiers:
        entry, tier = r[0], r[1]
        model = first_model(entry)
        if not model:
            continue
        chan, other = classify_ions(model)
        # Touching the nucleic acid is not the same as being a ligand: the
        # drop also contains glycerol, PEG, spermine and buffer, all of which
        # contact the DNA and none of which anyone wants to dock. The one
        # authoritative exclusion list lives in affinity_match.
        ligs = [k for k in model
                if k[0] == "het" and k[3] in keep.get(entry, ())
                and k[3] not in CATIONS
                and k[3] not in affinity_match.NONCOGNATE
                and len(model[k]) >= 6]
        waters = 0  # waters are stripped at parse; recorded for the protocol
        if not ligs:
            rows.append((entry, tier, meth.get(entry, "?"), "-", 0,
                         len(chan), len(other), 0.0, 0.0, 0.0, 0.0, 0.0))
            continue
        for k in ligs:
            pts = [list(a[1:]) for a in model[k]]
            c = E.centroid(pts)
            rows.append((entry, tier, meth.get(entry, "?"), k[3], len(pts),
                         len(chan), len(other), span(pts),
                         round(span(pts) + 2 * PAD, 1),
                         c[0], c[1], c[2]))

    with open("prep_spec.tsv", "w", encoding="utf-8", newline="") as fh:
        fh.write("pdb_id\ttier\tmethod\tcomp_id\tlig_atoms\tchannel_ions\t"
                 "other_ions\tlig_span_A\touter_box_A\tx\ty\tz\n")
        for r in rows:
            fh.write("%s\t%s\t%s\t%s\t%d\t%d\t%d\t%.1f\t%.1f\t%.2f\t%.2f\t%.2f\n" % r)
    return rows


if __name__ == "__main__":
    main()
