"""Score the pose-count and preparation sensitivity runs.

Both answer questions the second review left outstanding because they need
docking rather than reanalysis, and both are measured against the same
reference poses and the same per-instance cutoffs as the main table, so the
numbers are comparable with Table 3 line for line.

POSE COUNT. `dock/sensitivity.sh posecount` writes up to 100 poses per
instance from a single search. Truncating that list to the first N gives
recovery at N poses with the search held fixed, which is the comparison
Table 5's "never retained" column needs: whether a correct pose exists further
down the list, or was never generated. Running the four levels separately
would have confounded the pose count with the Vina-family irreproducibility of
3.10, so they come from one run.

PREPARATION. Two variants, scored at ten poses so they are comparable with
the main arms: `noion` strips the channel cations from the receptor, `ph74`
re-protonates the ligand at pH 7.4. Vina and Vinardo read atom types and not
partial charges, so no charge-model variant is attempted here -- it would be
vacuous for these arms by construction.

RMSD comes from `obrms -f`, as everywhere else in this project, so symmetry is
handled by graph matching rather than by a threshold.

    python3 sensitivity.py --rmsd        compute pose RMSDs (slow, runs obrms)
    python3 sensitivity.py               score and write sensitivity_summary.tsv
    python3 sensitivity.py --self-test
"""
import collections
import csv
import glob
import io
import math
import os
import random
import subprocess
import sys

import flips
import round2

LEVELS = (10, 20, 50, 100)
PREP_N = 10                      # the main arms' pose count
REPS = 20000                     # as 2.6, so the intervals are read the same way
SEED = 7
CLASH_A = 2.0                    # as 3.10's screen, so the two are comparable
RMSD_OUT = "sensitivity_rmsd.tsv"
SUMMARY = "sensitivity_summary.tsv"
TABLE = "pose_rmsd.tsv"
ARMS = {"vina": "smina Vina", "vinardo": "smina Vinardo"}
VARIANTS = ("n100", "noion", "ph74")


def cutoffs():
    """instance -> the cutoff the main table scored it at."""
    out = {}
    for r in csv.DictReader(io.open(TABLE, encoding="utf-8"), delimiter="\t"):
        out[r["instance"]] = float(r["rmsd_cut"])
    return out


def baseline():
    """(arm, instance) -> (top1_rmsd, best_rmsd) from the main run."""
    out = {}
    for r in csv.DictReader(io.open(TABLE, encoding="utf-8"), delimiter="\t"):
        if r["arm"] in ("vina", "vinardo") and r["top1_rmsd"] not in ("", "inf"):
            out[(r["arm"], r["instance"])] = (float(r["top1_rmsd"]),
                                              float(r["best_rmsd"]))
    return out


def pose_rmsds(ref, sdf):
    """RMSD of every pose in `sdf` to `ref`, in file order, via obrms -f."""
    p = subprocess.run(["obrms", "-f", ref, sdf], capture_output=True,
                       text=True, timeout=600)
    vals = []
    for line in p.stdout.splitlines():
        parts = line.strip().split()
        if parts:
            try:
                vals.append(float(parts[-1]))
            except ValueError:
                pass
    return vals


def build_rmsd():
    """Every pose of every sensitivity run, measured against its reference."""
    rows = []
    for sf in ARMS:
        for v in VARIANTS:
            d = "out/sens_%s_%s" % (sf, v)
            for path in sorted(glob.glob(os.path.join(d, "*.sdf"))):
                inst = os.path.basename(path)[:-4]
                ref = "prep/ref/%s.sdf" % inst
                if not os.path.exists(ref):
                    continue
                vals = pose_rmsds(ref, path)
                if not vals:
                    continue
                rows.append({"arm": sf, "variant": v, "instance": inst,
                             "n_poses": len(vals),
                             "rmsds": ",".join("%.3f" % x for x in vals)})
    with io.open(RMSD_OUT, "w", encoding="utf-8", newline="\n") as fh:
        w = csv.DictWriter(fh, ["arm", "variant", "instance", "n_poses", "rmsds"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    return rows


def read_rmsd(path=RMSD_OUT):
    out = {}
    for r in csv.DictReader(io.open(path, encoding="utf-8"), delimiter="\t"):
        out[(r["arm"], r["variant"], r["instance"])] = [
            float(x) for x in r["rmsds"].split(",") if x]
    return out


def recovery(rm, cut, n):
    """(top-1 hits, best-of-n hits, instances) over one arm and variant.

    `rm` is {instance: [rmsd per pose, in rank order]}. Truncating to the
    first n is what makes this a pose-count experiment rather than a re-run:
    pose 1 is the same pose at every level.
    """
    t = b = 0
    used = 0
    for inst, vals in rm.items():
        c = cut.get(inst)
        if c is None or not vals:
            continue
        used += 1
        head = vals[:n]
        t += vals[0] <= c
        b += min(head) <= c
    return t, b, used


def gain_interval(per, cut, lo=10, hi=100):
    """Cluster bootstrap of the best-of-hi minus best-of-lo gain, in points.

    Resampled over sequence clusters and not over instances, for the reason
    2.6 gives: two instances of one sequence are not independent evidence, and
    an instance-level interval would be too narrow. An interval that excludes
    zero is the criterion the deficit comparison is already held to.
    """
    groups = [g for g in round2.clusters_of(
        [i for i in per if i in cut]).values() if g]
    if not groups:
        return None
    rnd = random.Random(SEED)
    obs = None
    draws = []
    for rep in range(REPS + 1):
        pick = groups if rep == 0 else [rnd.choice(groups)
                                        for _ in range(len(groups))]
        n = a = b = 0
        for g in pick:
            for i in g:
                v, c = per[i], cut[i]
                n += 1
                a += min(v[:lo]) <= c
                b += min(v[:hi]) <= c
        if not n:
            continue
        d = 100.0 * (b - a) / n
        if rep == 0:
            obs = d
        else:
            draws.append(d)
    draws.sort()
    k = len(draws)
    return (obs, draws[int(0.025 * k)], draws[int(0.975 * k)],
            len(groups), sum(d <= 0 for d in draws) / float(k))


def deep_clash(per, cut, lo=10):
    """Instances whose first correct pose sits beyond rank `lo`.

    A pose counted as correct at rank 73 is worth nothing if it is physically
    impossible, and 3.10's screen only ever looked at rank 1.
    """
    out = []
    for inst, vals in sorted(per.items()):
        c = cut.get(inst)
        if c is None or min(vals[:lo]) <= c:
            continue                       # already found in the top `lo`
        hit = [k for k, x in enumerate(vals) if x <= c]
        if hit:
            out.append((inst, hit[0] + 1))
    return out


def deep_clash_run(sf, per, cut):
    """Closest heavy-heavy receptor contact for each of those poses.

    Same geometry and the same threshold as 3.10's screen, so the two numbers
    can be read side by side.
    """
    cache, res = {}, []
    for inst, rank in deep_clash(per, cut):
        pdb = "prep/rec/%s.pdb" % inst.split("_")[0]
        pf = "out/sens_%s_n100/%s.sdf" % (sf, inst)
        if not (os.path.exists(pdb) and os.path.exists(pf)):
            continue
        if pdb not in cache:
            rec = []
            for ln in io.open(pdb, encoding="utf-8"):
                if ln.startswith(("ATOM", "HETATM")):
                    e = (ln[76:78] or ln[12:14]).strip().upper()
                    if e and e != "H":
                        rec.append((float(ln[30:38]), float(ln[38:46]),
                                    float(ln[46:54])))
            cache[pdb] = rec
        if not cache[pdb]:
            continue
        recs = flips.recs(io.open(pf, encoding="utf-8").read())
        if rank > len(recs):
            continue
        el, xyz = flips.atoms(recs[rank - 1])
        lig = [p for e, p in zip(el, xyz) if e.upper() != "H"]
        if not lig:
            continue
        res.append((min(math.dist(a, b) for a in lig for b in cache[pdb]),
                    inst, rank))
    return res


def build():
    rm = read_rmsd()
    cut = cutoffs()
    base = baseline()
    flat = []

    # pose count: the same search, read at four depths
    for sf in ARMS:
        per = {i: v for (a, vv, i), v in rm.items() if a == sf and vv == "n100"}
        if not per:
            continue
        flat.append(("%s_n100_instances" % sf, len(per)))
        flat.append(("%s_n100_poses_median" % sf,
                     sorted(len(v) for v in per.values())[len(per) // 2]))
        flat.append(("%s_n100_poses_max" % sf, max(len(v) for v in per.values())))
        for n in LEVELS:
            t, b, used = recovery(per, cut, n)
            flat += [("%s_at%d_n" % (sf, n), used),
                     ("%s_at%d_top1" % (sf, n), "%.1f" % (100.0 * t / used)),
                     ("%s_at%d_best" % (sf, n), "%.1f" % (100.0 * b / used))]
        # what the extra poses buy, in points of benchmark
        t10, b10, used = recovery(per, cut, 10)
        _, b100, _ = recovery(per, cut, 100)
        flat.append(("%s_gain_10_to_100" % sf,
                     "%.1f" % (100.0 * (b100 - b10) / used)))
        # and how often the FIRST correct pose sits beyond rank 10
        deep = 0
        for inst, vals in per.items():
            c = cut.get(inst)
            if c is None:
                continue
            hit = [k for k, x in enumerate(vals) if x <= c]
            if hit and hit[0] >= 10:
                deep += 1
        flat.append(("%s_first_hit_beyond_10" % sf, deep))
        # an unguarded 21-point claim is exactly what the last audit removed
        gi = gain_interval(per, cut)
        if gi:
            obs, lo95, hi95, ncl, ple0 = gi
            flat += [("%s_gain_obs" % sf, "%.1f" % obs),
                     ("%s_gain_lo" % sf, "%.1f" % lo95),
                     ("%s_gain_hi" % sf, "%.1f" % hi95),
                     ("%s_gain_clusters" % sf, ncl),
                     ("%s_gain_frac_le0" % sf, "%.3f" % ple0)]
        # and a correct pose at rank 73 is worth nothing if it cannot exist
        dc = deep_clash_run(sf, per, cut)
        if dc:
            dc.sort()
            flat += [("%s_deep_n" % sf, len(dc)),
                     ("%s_deep_min_contact" % sf, "%.2f" % dc[0][0]),
                     ("%s_deep_median_contact" % sf,
                      "%.2f" % dc[len(dc) // 2][0]),
                     ("%s_deep_below_cut" % sf,
                      sum(x[0] < CLASH_A for x in dc))]

    # preparation: ten poses, so it lines up with the main arms
    for sf in ARMS:
        for v in ("noion", "ph74"):
            per = {i: vv for (a, var, i), vv in rm.items()
                   if a == sf and var == v}
            if not per:
                continue
            t, b, used = recovery(per, cut, PREP_N)
            flat += [("%s_%s_n" % (sf, v), used),
                     ("%s_%s_top1" % (sf, v), "%.1f" % (100.0 * t / used)),
                     ("%s_%s_best" % (sf, v), "%.1f" % (100.0 * b / used))]
            # paired against the main run on the instances both answered
            both = [i for i in per if (sf, i) in base]
            if both:
                mt = sum(base[(sf, i)][0] <= cut[i] for i in both)
                mb = sum(base[(sf, i)][1] <= cut[i] for i in both)
                vt = sum(per[i][0] <= cut[i] for i in both)
                vb = sum(min(per[i][:PREP_N]) <= cut[i] for i in both)
                flat += [("%s_%s_paired_n" % (sf, v), len(both)),
                         ("%s_%s_paired_main_top1" % (sf, v),
                          "%.1f" % (100.0 * mt / len(both))),
                         ("%s_%s_paired_var_top1" % (sf, v),
                          "%.1f" % (100.0 * vt / len(both))),
                         ("%s_%s_paired_main_best" % (sf, v),
                          "%.1f" % (100.0 * mb / len(both))),
                         ("%s_%s_paired_var_best" % (sf, v),
                          "%.1f" % (100.0 * vb / len(both)))]

    with io.open(SUMMARY, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("key\tvalue\n")
        for k, v in flat:
            fh.write("%s\t%s\n" % (k, v))
    return dict(flat)


def read_summary(path=SUMMARY):
    d = {}
    for i, line in enumerate(io.open(path, encoding="utf-8")):
        if i:
            k, v = line.rstrip("\n").split("\t")
            d[k] = v
    return d


def _selftest():
    cut = {"A": 2.0, "B": 2.0, "C": 5.0}

    # pose 1 decides top-1 at every level; best-of-n can only improve with n
    rm = {"A": [3.0, 1.5] + [9.0] * 30,          # correct pose at rank 2
          "B": [1.0] + [9.0] * 40,               # correct pose first
          "C": [9.0] * 60 + [4.0]}               # correct pose at rank 61
    t, b, n = recovery(rm, cut, 10)
    assert (t, b, n) == (1, 2, 3), (t, b, n)     # B top-1; A and B within 10
    t, b, n = recovery(rm, cut, 100)
    assert (t, b, n) == (1, 3, 3), (t, b, n)     # C only appears past 60
    # monotone in n, which is the property the whole experiment rests on
    prev = -1
    for k in (1, 10, 20, 50, 100):
        _, bb, _ = recovery(rm, cut, k)
        assert bb >= prev, (k, bb, prev)
        prev = bb
    # top-1 must not move with n at all
    tops = {recovery(rm, cut, k)[0] for k in (1, 10, 20, 50, 100)}
    assert tops == {1}, tops

    # an instance with no cutoff is skipped, not counted as a miss
    assert recovery({"Z": [0.1]}, cut, 10) == (0, 0, 0)

    # a cutoff of 5.0 is honoured, not replaced by 2.0
    assert recovery({"C": [4.0]}, cut, 10) == (1, 1, 1)

    # the bootstrap must reproduce the point estimate exactly at rep 0
    per = {"A": [3.0] * 50 + [1.0] * 50, "B": [1.0] * 100, "C": [9.0] * 100}
    cut2 = {"A": 2.0, "B": 2.0, "C": 2.0}
    gi = gain_interval(per, cut2)
    assert gi is not None
    obs, lo95, hi95, ncl, _ = gi
    assert abs(obs - 100.0 / 3) < 1e-9, obs      # A alone converts, 1 of 3
    assert lo95 <= obs <= hi95, (lo95, obs, hi95)
    # a gain that is always zero must give an interval containing zero
    gi0 = gain_interval({"B": [1.0] * 100}, {"B": 2.0})
    assert gi0[0] == 0.0 and gi0[1] <= 0 <= gi0[2], gi0

    # deep_clash skips instances already solved inside the top ten
    assert deep_clash({"B": [1.0] * 100}, {"B": 2.0}) == []
    # and reports the 1-based rank of the first correct pose
    assert deep_clash({"A": [9.0] * 30 + [1.0] * 70}, {"A": 2.0}) == [("A", 31)]

    # obrms output parsing: last field of each line, non-numeric lines ignored
    class P:
        stdout = "1ABC  0.512\nheader junk\n1ABC  2.004\n\n"
    import unittest.mock as m
    with m.patch("subprocess.run", return_value=P):
        assert pose_rmsds("r.sdf", "p.sdf") == [0.512, 2.004]
    print("sensitivity self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest()
    elif "--rmsd" in sys.argv:
        r = build_rmsd()
        print("wrote %s: %d run-instances" % (RMSD_OUT, len(r)))
    else:
        d = build()
        print("wrote %s: %d figures" % (SUMMARY, len(d)))
        for sf in ARMS:
            if "%s_at10_top1" % sf in d:
                print("  %-8s top-1/best at 10,20,50,100: %s" % (sf, "  ".join(
                    "%s/%s" % (d["%s_at%d_top1" % (sf, n)], d["%s_at%d_best" % (sf, n)])
                    for n in LEVELS)))
                print("           best-of-N gain from 10 to 100: %s points, "
                      "first correct pose beyond rank 10 in %s instances"
                      % (d["%s_gain_10_to_100" % sf], d["%s_first_hit_beyond_10" % sf]))
        for sf in ARMS:
            for v in ("noion", "ph74"):
                k = "%s_%s_paired_var_top1" % (sf, v)
                if k in d:
                    print("  %-8s %-5s top-1 %s vs %s main, best %s vs %s (n=%s)"
                          % (sf, v, d[k], d["%s_%s_paired_main_top1" % (sf, v)],
                             d["%s_%s_paired_var_best" % (sf, v)],
                             d["%s_%s_paired_main_best" % (sf, v)],
                             d["%s_%s_paired_n" % (sf, v)]))
