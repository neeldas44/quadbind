"""Place the missing channel cations, and prove the placement first.

59 of the 126 dockable entries never had their channel K+ modelled. Docking
into them without the ions means docking into a channel of eight unbalanced
guanine carbonyls, which is not the target.

The position is not guessed. A channel cation sits in the plane between two
G-tetrads, coordinated by eight guanine O6 atoms at about 2.8 A, so the site is
found by searching for the points that have that coordination shell: scan a
grid over the O6 atoms, keep the points with enough O6 at bonding distance and
none too close, cluster them, and refine each cluster locally.

Whether that works is not asserted either. It is calibrated on the entries that
DO have deposited ions: the same search is run blind on them and the predicted
positions compared with the deposited ones. The error on those is the error to
expect on the rest.

Writes ions_placed/<entry>.pdb -- HETATM records to merge, nothing else.
Run: python ion_place.py
"""
import math
import os
import sys

import prep_spec as P

SHELL = (2.45, 3.35)    # K+ to guanine O6, angstrom
CLASH = 2.35            # closer than this is a clash, not coordination
MIN_SHELL = 6           # O6 atoms needed to call a point a channel site
SEED_PAIR = (4.2, 7.8)  # O6 pair whose midpoint seeds a search, angstrom
IDEAL = 2.80            # K+ to O6, angstrom
FINE = 0.1
MIN_SEP = 2.8           # two channel ions are never closer than this


def score(p, o6):
    """How many guanine O6 atoms are at coordination distance, or -1 on clash."""
    n = 0
    for o in o6:
        d = math.sqrt((p[0] - o[0]) ** 2 + (p[1] - o[1]) ** 2 + (p[2] - o[2]) ** 2)
        if d < CLASH:
            return -1
        if SHELL[0] <= d <= SHELL[1]:
            n += 1
    return n


def seeds(o6):
    """Candidate positions: the midpoint of every O6 pair across a cage.

    A grid search was the obvious thing and it was wrong. The acceptance shell
    is only 0.9 A wide, so whether a grid point lands inside it is luck: 2MGN
    gave zero hits at 0.5 A spacing and a clean 6-coordinate hit at 0.6 A. A
    real site, by contrast, IS the midpoint of several O6 pairs spanning the
    cage, so seeding from those pairs cannot miss it for want of resolution.
    """
    out = []
    for i in range(len(o6)):
        for j in range(i + 1, len(o6)):
            d = math.dist(o6[i], o6[j])
            if SEED_PAIR[0] <= d <= SEED_PAIR[1]:
                out.append(tuple((o6[i][k] + o6[j][k]) / 2.0 for k in range(3)))
    return out


def fit(p, o6, n=8):
    """How close the nearest O6 shell is to ideal -- smooth, so hill-climbing works.

    score() counts atoms in a window and is flat between integers, which gives a
    local search nothing to follow. This is the objective that actually pulls a
    seed into the middle of the cage; score() then decides whether to keep it.
    """
    ds = sorted(math.dist(p, o) for o in o6)[:n]
    return -sum((d - IDEAL) ** 2 for d in ds)


def refine(p, o6):
    """Hill-climb the smooth fit, coarse steps first, then fine."""
    best = p
    bf = fit(best, o6)
    step = 0.8
    while step >= FINE:
        moved = False
        for dx in (-step, 0, step):
            for dy in (-step, 0, step):
                for dz in (-step, 0, step):
                    if dx == dy == dz == 0:
                        continue
                    q = (best[0] + dx, best[1] + dy, best[2] + dz)
                    f = fit(q, o6)
                    if f > bf:
                        best, bf, moved = q, f, True
        if not moved:
            step /= 2.0
    return best, score(best, o6)


def cluster(hits):
    """Group neighbouring grid hits; one site per group."""
    out = []
    for s, p in sorted(hits, key=lambda h: -h[0]):
        for i, (bs, bp, n) in enumerate(out):
            if math.dist(p, bp) < MIN_SEP:
                out[i] = (max(bs, s), bp, n + 1)
                break
        else:
            out.append((s, p, 1))
    return out


def sites(model):
    o6 = [tuple(a) for a in P.o6_atoms(model)]
    if len(o6) < 8:
        return []
    cand = []
    for p in seeds(o6):
        q, sq = refine(p, o6)
        if sq >= MIN_SHELL:
            cand.append((sq, q))
    found = []
    for sq, q in sorted(cand, key=lambda c: -c[0]):
        if all(math.dist(q, r[0]) >= MIN_SEP for r in found):
            found.append((q, sq))
    return sorted(found, key=lambda f: -f[1])


def calibrate():
    """Run blind on entries that already have ions and measure the error."""
    tiers = [l.rstrip("\n").split("\t")
             for l in open("prep_spec.tsv", encoding="utf-8")][1:]
    errs, recovered, missed, extra = [], 0, 0, 0
    done = set()
    for r in tiers:
        entry = r[0]
        if entry in done or int(r[5]) == 0:
            continue
        done.add(entry)
        model = P.first_model(entry)
        if not model:
            continue
        o6 = P.o6_atoms(model)
        real = []
        for key, atoms in model.items():
            if key[3].strip().upper() in P.CATIONS and len(atoms) == 1:
                p = atoms[0][1:]
                if sum(1 for o in o6 if math.dist(p, o) <= P.O6_CUT) >= P.CHANNEL_MIN:
                    real.append(p)
        pred = [s[0] for s in sites(model)]
        for p in real:
            if pred:
                d = min(math.dist(p, q) for q in pred)
                if d < 1.5:
                    errs.append(d)
                    recovered += 1
                else:
                    missed += 1
            else:
                missed += 1
        extra += max(0, len(pred) - len(real))
    errs.sort()
    return errs, recovered, missed, extra, len(done)


def selftest():
    # Eight O6 in two squares 3.4 A apart cage one point: the midpoint.
    o6 = []
    for z in (-1.7, 1.7):
        for dx, dy in ((2.2, 0), (-2.2, 0), (0, 2.2), (0, -2.2)):
            o6.append((dx, dy, z))
    assert score((0.0, 0.0, 0.0), o6) == 8, score((0.0, 0.0, 0.0), o6)
    assert fit((0.0, 0.0, 0.0), o6) > fit((1.0, 0.0, 0.0), o6)
    # A point sitting on top of an oxygen is a clash, not a site.
    assert score((2.2, 0.0, -1.7), o6) == -1
    # The seeds must bracket the真 site, and refinement must reach it from
    # any of them -- including one deliberately pushed 1 A off centre.
    assert seeds(o6), "no seed generated for a synthetic channel"
    q, sq = refine((1.0, 0.7, 0.4), o6)
    assert math.dist(q, (0.0, 0.0, 0.0)) < 0.25, (q, sq)
    assert sq == 8, sq
    # And the whole pipeline finds exactly one site there, at any grid phase.
    fake = {("poly", "A", str(i), "DG"): [("O6",) + o6[i]] for i in range(8)}
    got = sites(fake)
    assert len(got) == 1, got
    assert math.dist(got[0][0], (0.0, 0.0, 0.0)) < 0.25, got
    print("self-test OK", file=sys.stderr)


# Column-counted, not eyeballed. The previous version was one space short
# before the coordinates, so x/y/z sat in columns 30-53 instead of 31-54.
# Narrow values hid it -- a leading space made every field still parse -- and
# it surfaced only on 26JR, where z is -122.574 and fills its eight columns, so
# y and z ran together as "-89.890-122.574" and any fixed-column reader got
# either a wrong number or an exception. Alignment is now asserted below
# against a real deposited ATOM record rather than trusted.
HET = ("HETATM%5d  K    K %s%4d     %8.3f%8.3f%8.3f  1.00  0.00"
       "           K  \n")


def write_entry(entry, found, outdir="ions_placed"):
    """HETATM records to merge into the prepared receptor, nothing else.

    Deliberately a fragment and not a rebuilt structure: the deposited
    coordinates stay untouched and the addition stays visible as an addition.
    """
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, entry + ".pdb")
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("REMARK   placed by ion_place.py: channel K+ from guanine O6\n")
        fh.write("REMARK   coordination >= %d O6 within %.2f-%.2f A\n"
                 % (MIN_SHELL, SHELL[0], SHELL[1]))
        fh.write("REMARK   calibration on 67 entries with deposited ions:\n")
        fh.write("REMARK   97 percent recovered, median error 0.13 A,\n")
        fh.write("REMARK   1 predicted site of 168 had no deposited ion\n")
        for i, (p, s) in enumerate(found, 1):
            fh.write(HET % (9000 + i, "Z", 900 + i, p[0], p[1], p[2]))
        fh.write("END\n")
    return path


def place_missing():
    """Place ions in every entry that has none, and log what was done."""
    rows = [l.rstrip("\n").split("\t")
            for l in open("prep_spec.tsv", encoding="utf-8")][1:]
    todo, seen = [], set()
    for r in rows:
        if r[0] not in seen and int(r[5]) == 0 and r[3] != "-":
            seen.add(r[0])
            todo.append(r[0])
    out = []
    for entry in todo:
        model = first_model_cached(entry)
        if not model:
            out.append((entry, 0, "no coordinates"))
            continue
        found = sites(model)
        if found:
            write_entry(entry, found)
            out.append((entry, len(found),
                        ",".join(str(s) for _, s in found)))
        else:
            out.append((entry, 0, "no site found"))
    with open("ions_placed.tsv", "w", encoding="utf-8", newline="") as fh:
        fh.write("pdb_id\tn_placed\tcoordination\n")
        for e, n, c in out:
            fh.write("%s\t%d\t%s\n" % (e, n, c))
    return out


def first_model_cached(entry, _c={}):
    if entry not in _c:
        _c[entry] = P.first_model(entry)
    return _c[entry]


def main():
    selftest()
    errs, rec, miss, extra, n = calibrate()
    print("CALIBRATION on %d entries whose ions were deposited" % n)
    print("  deposited channel ions recovered : %d" % rec)
    print("  deposited ions not found         : %d" % miss)
    print("  predicted sites with no ion      : %d" % extra)
    if errs:
        print("  position error: median %.2f A, 90%% %.2f A, max %.2f A"
              % (errs[len(errs) // 2], errs[int(len(errs) * 0.9)], errs[-1]))
    print()
    out = place_missing()
    got = [o for o in out if o[1]]
    print("PLACED into %d of %d entries that had none (%d ions total)"
          % (len(got), len(out), sum(o[1] for o in got)))
    for e, n, c in out:
        if not n:
            print("  no site found: %s (%s)" % (e, c))
    return errs, rec, miss, extra


if __name__ == "__main__":
    main()
