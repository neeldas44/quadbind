"""Can the tight box forbid a valid pose, and does it bias the search?

Two separate worries, one geometric and one methodological.

CLIPPING. smina's --autobox_ligand builds the box FROM the reference ligand's
bounding box and then adds a margin, so the crystal pose always fits with that
margin to spare. What can still be squeezed is a DOCKED conformer more
extended than the crystal one, or a rotation of it: Vina needs every atom
inside the box. A pose the box forbade outright never shows up as a distant
centroid, so distance alone cannot see this -- only pose counts and hit flips
can.

ORIENTATION BIAS, which is the worse of the two. The autobox is the reference
ligand's bounding box, so it is ANISOTROPIC and its long axis is the crystal
ligand's long axis. A box like that quietly encodes the right answer's
orientation. Glide's box is a CUBE on the reference centroid and encodes no
such thing. If the autoboxes are strongly anisotropic then the tight arm is
not merely fair, it is flattered, and a cube is the honest comparison.
"""
import math
import os
import sys

import qc_composition as q


def extents(path):
    """(dx, dy, dz) of the heavy atoms of a PDB."""
    xs, ys, zs = [], [], []
    for l in open(path, encoding="utf-8", errors="replace"):
        if l.startswith(("ATOM", "HETATM")):
            if (l[76:78].strip() or l[12:16].strip()[:1]).upper() == "H":
                continue
            xs.append(float(l[30:38]))
            ys.append(float(l[38:46]))
            zs.append(float(l[46:54]))
    if not xs:
        return None
    return (max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs))


def inner(span):
    return 10 if span < 20.0 else (12 if span < 24.0 else 14)


def selftest():
    import tempfile
    p = os.path.join(tempfile.gettempdir(), "qb_clip.pdb")
    open(p, "w").write(
        "ATOM      1  C   LIG A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "ATOM      2  C   LIG A   1       4.000   2.000   1.000  1.00  0.00           C\n"
        "ATOM      3  H   LIG A   1      99.000  99.000  99.000  1.00  0.00           H\n")
    e = extents(p)
    assert e and abs(e[0] - 4.0) < 1e-6 and abs(e[1] - 2.0) < 1e-6, e
    os.unlink(p)
    assert inner(19.9) == 10 and inner(20.0) == 12 and inner(24.0) == 14
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    rows = [l.rstrip("\n").split("\t")
            for l in open("dock/instances.tsv", encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    aniso, cannot_rotate, tight_small = [], [], []
    n = 0
    for r in rows[1:]:
        inst = r[h["ref_file"]][:-4]
        span = float(r[h["lig_span_A"]])
        rp = "dock/ref/%s.pdb" % inst
        if not os.path.exists(rp):
            continue
        e = extents(rp)
        if not e:
            continue
        add = inner(span) / 2.0
        box = tuple(x + 2 * add for x in e)
        n += 1
        aniso.append(max(box) / min(box))
        # the ligand needs its longest dimension to fit along EVERY axis to
        # rotate freely; where it does not, orientations are forbidden
        if span > min(box):
            cannot_rotate.append((inst, span, min(box), max(box)))
        # and the crystal pose itself must have room: margin is `add` a side
        if add < 4.0:
            tight_small.append(inst)
    aniso.sort()
    print("  instances examined: %d" % n)
    print("  box anisotropy (longest/shortest edge): median %.2f, 90th %.2f, max %.2f"
          % (aniso[len(aniso) // 2], aniso[int(len(aniso) * 0.9)], aniso[-1]))
    print("  boxes that are effectively a cube (<1.2): %d of %d"
          % (sum(1 for a in aniso if a < 1.2), n))
    print()
    print("  ligands whose longest dimension exceeds the SHORTEST box edge")
    print("  (so some rotations are forbidden): %d of %d" % (len(cannot_rotate), n))
    for inst, s, lo, hi in sorted(cannot_rotate, key=lambda x: x[1] / x[2],
                                  reverse=True)[:8]:
        print("    %-22s span %5.1f  box %5.1f x ... x %5.1f" % (inst, s, lo, hi))


def hit_flips():
    """Did the tighter box LOSE any hit it should have kept?

    A pose the box forbade outright never appears as a distant centroid, so
    the site-occupancy check cannot see it. Only a paired hit comparison can:
    an instance that was a hit in the loose box and a miss in the tight one is
    a candidate for having been clipped.

    Since the tight box is now Glide's own box, verbatim, a pose Glide could
    find is geometrically available to smina too -- so a loss here would mean
    something other than clipping, and is worth looking at either way.
    """
    import collections
    rows = [l.rstrip("\n").split("\t")
            for l in open("pose_rmsd.tsv", encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    drop = {l.split("\t")[1]
            for l in open("excluded.tsv", encoding="utf-8").read().splitlines()[1:]
            if "\t" in l}
    got = collections.defaultdict(dict)
    npose = collections.defaultdict(dict)
    for r in rows[1:]:
        inst = r[h["instance"]]
        if inst in drop:
            continue
        arm = r[h["arm"]]
        got[arm][inst] = (r[h["hit_top1"]] in ("1", "True", "yes"),
                          r[h["hit_best"]] in ("1", "True", "yes"))
        try:
            npose[arm][inst] = int(r[h["poses"]])
        except ValueError:
            npose[arm][inst] = 0
    for loose, tight in (("vina", "vina_tight"), ("vinardo", "vinardo_tight")):
        both = sorted(set(got[loose]) & set(got[tight]))
        if not both:
            print("  %s: nothing paired yet" % loose)
            continue
        lost_t = [i for i in both if got[loose][i][0] and not got[tight][i][0]]
        gain_t = [i for i in both if got[tight][i][0] and not got[loose][i][0]]
        lost_b = [i for i in both if got[loose][i][1] and not got[tight][i][1]]
        gain_b = [i for i in both if got[tight][i][1] and not got[loose][i][1]]
        fewer = [(i, npose[loose][i], npose[tight][i]) for i in both
                 if npose[tight][i] < npose[loose][i]]
        print("  %s -> %s, paired on %d instances" % (loose, tight, len(both)))
        print("    top-1    lost %d, gained %d" % (len(lost_t), len(gain_t)))
        print("    best-10  lost %d, gained %d" % (len(lost_b), len(gain_b)))
        print("    fewer poses returned in the tight box: %d" % len(fewer))
        for i in lost_b[:8]:
            print("      LOST in tight: %s" % i)
        for i, a_, b_ in fewer[:5]:
            print("      poses %s: %d -> %d" % (i, a_, b_))
        print()


if __name__ == "__main__":
    if "--flips" in sys.argv:
        hit_flips()
    else:
        main()
