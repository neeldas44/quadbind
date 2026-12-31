"""Score every docked pose against the deposited one. Runs inside WSL.

RMSD here is symmetry-corrected, via openbabel's obrms. That is not a detail:
most of this benchmark's ligands are flat, highly symmetric aromatics, and a
naive atom-order RMSD on a two-fold symmetric acridine can report 6 A for a
pose that is right, simply because it matched each end to the wrong end.

Both sides need bond orders, so the reference is prep/ref/<instance>.sdf
(deposited coordinates, bonds from preparation), never dock/ref/*.pdb.

A hit is RMSD <= the entry's own rmsd_cut_A, which is 2.0 A for most and the
ensemble's own spread where the NMR models disagree by more than that. top1 is
the pose the program ranked first; best is the best of the poses it returned,
reported separately because quoting only best-of-N inflates every method.

Run:  python3 score_poses.py          (inside WSL, from the project root)
"""
import csv
import glob
import pose_bonds
import gzip
import os
import shutil
import subprocess
import sys
import tempfile

OBRMS = os.environ.get("OBRMS", "obrms")
# Scoring rule for metal bonds, changed 25 December.
#
#   strip  (default) -- remove every bond touching a metal, from the reference
#                       and from every pose, so neither side's graph depends on
#                       a distance threshold or on who prepared it.
#   repair (legacy)  -- re-derive the pose's metal bonds at 2.60 A and take the
#                       reference's bonds as prepared. This is what every figure
#                       published before 25 December used; kept so they can be
#                       reproduced exactly.
#
# Why it changed: the two sides were being treated differently. A pose's metal
# bonds were re-derived from its own coordinates; the reference's were fixed
# once at preparation. For a ligand whose donors sit near 2.60 A there is then
# no single reference that matches every pose, and eleven rows scored inf for
# that reason alone -- counted in n AND as misses, so Glide XP was being
# charged for a scoring artefact. METALS.md has the diagnosis; RESULTS.md has
# what the change did to every figure, including the part that favours us.
METAL_RULE = os.environ.get("METAL_RULE", "strip")
if METAL_RULE not in ("strip", "repair"):
    raise SystemExit("METAL_RULE must be 'strip' or 'repair', not %r" % METAL_RULE)
FIXED_TOPOLOGY = METAL_RULE == "strip"
OUT = os.environ.get("POSE_RMSD_OUT", "pose_rmsd.tsv")
# Every per-pose RMSD, not just the first and the best. The values are
# already computed to derive those two; keeping them costs one more column
# and is what any analysis of WHICH pose a scoring function picked needs.
# A sidecar rather than a column in OUT, so pose_rmsd.tsv stays byte for byte
# what it was and no existing consumer or gate check has to be touched.
ALL_OUT = os.environ.get("POSE_RMSD_ALL_OUT", "pose_rmsd_all.tsv")
REF = os.path.join("prep", "ref")
# where each arm's poses live, and how the file is named
ARMS = [("glide", "sp", "glide/dock_sp/%s_lib.sdfgz"),
        ("glide", "sp_na", "glide/dock_sp_na/%s_lib.sdfgz"),
        ("glide", "xp", "glide/dock_xp/%s_lib.sdfgz"),
        ("glide", "xp_na", "glide/dock_xp_na/%s_lib.sdfgz"),
        ("smina", "vina", "out/smina/%s.sdf"),
        ("smina", "vinardo", "out/vinardo/%s.sdf"),
        # Same two scoring functions in a box built by Glide's own rule, so
        # the comparison is like for like: the loose box gave Smina 3.5x the
        # search volume, which is a harder question and not a worse function.
        ("smina", "vina_tight", "out/smina_tight/%s.sdf"),
        ("smina", "vinardo_tight", "out/vinardo_tight/%s.sdf"),
        ("rxdock", "default", "out/rxdock/%s.sd"),
        # DOCK 6. One directory per instance, so the pattern ends in a
        # filename rather than naming the instance itself.
        #   ambcc -- AM1-BCC charges, the native scheme, 165 of 206 instances
        #   eem   -- EEM charges, which cover all 206 including every metal
        #   gbsa  -- EEM charges plus Hawkins GB/SA rescoring of the same poses
        # A second DOCK 6 charge model was planned, but there is none that
        # works on these receptors. Measured on 2JT7 (25 December):
        # eem converts the receptor and sums to exactly -20.000 for its 20
        # phosphates; gasteiger and mmff94 each convert 0 molecules, because
        # neither has a parameter for the channel K+; "ambcc" is not an
        # OpenBabel model at all. EEM is therefore the only charge arm.
        ("dock6", "d6_eem", "out/dock6_eem/%s/out_scored.mol2"),
        ("dock6", "d6_gbsa", "out/dock6_gbsa/%s/out_scored.mol2")]


def plain(path, tmp):
    """A path obrms can read: gunzip if needed, then put metal bonds back.

    Glide XP writes its poses without the metal-ligand bonds -- 132 where the
    reference has 144 for 2MCC_RUL_A101 -- so obrms sees a fragmented pose
    against a connected reference and returns inf. Eighteen XP instances were
    scored as misses for that alone; 2MCC_RUL_A101 is really a 1.70 A hit.
    pose_bonds re-adds a bond wherever a metal and a donor are within 2.6 A,
    and is idempotent, so a file that needs nothing is left as it is.

    DOCK 6 writes mol2, which pose_bonds cannot parse, so it is converted to
    SDF first. Without that the strip silently fails and every metal instance
    scores inf.
    """
    if path.endswith(".sdfgz"):
        out = os.path.join(tmp, os.path.basename(path)[:-6] + ".sdf")
        with gzip.open(path, "rb") as a, open(out, "wb") as b:
            shutil.copyfileobj(a, b)
    elif path.endswith(".mol2"):
        # Name it after the instance, not out_scored, or every DOCK 6 arm
        # would collide on one temp file.
        tag = os.path.basename(os.path.dirname(path))
        out = os.path.join(tmp, tag + ".d6.sdf")
        subprocess.run(["obabel", path, "-O", out], stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL, check=False)
        if not os.path.exists(out) or os.path.getsize(out) == 0:
            return path          # let the caller's own checks reject it
        # DOCK 6 types a metal it has no parameters for as "Any", and
        # openbabel then writes the element as "*". The strip below would see
        # no metal in the pose while the reference loses 12 bonds, so obrms
        # compares two different graphs and returns inf. This recovers the
        # element from the mol2 atom name. Without it, all 38 metal instances
        # score inf in both DOCK 6 arms -- 19% of the arm, and exactly the
        # instances the other nine arms score normally.
        pose_bonds.fix_dummy_elements(out, path)
    else:
        out = os.path.join(tmp, os.path.basename(path))
        shutil.copyfile(path, out)
    try:
        if FIXED_TOPOLOGY:
            pose_bonds.strip_file(out, out)
        else:
            pose_bonds.repair_file(out, out)
    except Exception:
        pass            # a pose we cannot parse is obrms's problem, not ours
    return out


def reference(inst, tmp):
    """The reference obrms is given, under whichever topology rule is active.

    Default ("strip"): the file with every metal bond removed, matching what
    plain() then does to the poses -- both sides get the same treatment, which
    is the whole point; the eleven inf rows existed because they did not.
    "repair": prep/ref as stored, which is what every pre-25-December figure
    used.
    """
    src = os.path.join(REF, inst + ".sdf")
    if not FIXED_TOPOLOGY or not os.path.exists(src):
        return src
    out = os.path.join(tmp, "ref_" + inst + ".sdf")
    try:
        pose_bonds.strip_file(src, out)
        return out
    except Exception:
        return src


def rmsds(ref, poses):
    """One RMSD per pose, in the order the file holds them.

    In place: obrms is not asked to superpose (no -m). A docking benchmark
    compares the pose where the program put it against the pose the
    depositor found; a best-fit superposition first would measure shape
    agreement and call it pose prediction.
    """
    # -f, or obrms pairs the files by index: one reference against ten poses
    # silently scores only the first and reports a single number, so every
    # best-of-N figure would have been the top-1 figure wearing a hat.
    p = subprocess.run([OBRMS, "-f", ref, poses], capture_output=True,
                       text=True)
    out = []
    for line in p.stdout.splitlines():
        # "RMSD 1 : 1.234"  /  "RMSD 1 1.234" -- obrms has used both
        parts = line.replace(":", " ").split()
        if parts and parts[0].upper() == "RMSD":
            try:
                out.append(float(parts[-1]))
            except ValueError:
                pass
    return out


def selftest():
    assert rmsds.__doc__
    # The parser must survive both of obrms's output shapes and ignore noise.
    global subprocess
    real = subprocess.run
    try:
        # The real shape obrms emits, colon in the molecule name and all.
        subprocess.run = lambda *a, **k: type("R", (), {
            "stdout": ("a warning line\n"
                       "RMSD :prep_work\\1L1H\\x_raw.mae:1 2.09862\n"
                       "RMSD :prep_work\\1L1H\\x_raw.mae:1 1.48542\n")})()
        assert rmsds("x", "y") == [2.09862, 1.48542]
    finally:
        subprocess.run = real
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    rows = [l.rstrip("\n").split("\t")
            for l in open(os.path.join("dock", "instances.tsv"),
                          encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    tmp = tempfile.mkdtemp()
    out = open(OUT, "w", encoding="utf-8", newline="")
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(["pdb_id", "instance", "program", "arm", "poses",
                "top1_rmsd", "best_rmsd", "rmsd_cut", "hit_top1", "hit_best"])
    allout = open(ALL_OUT, "w", encoding="utf-8", newline="")
    aw = csv.writer(allout, delimiter="\t", lineterminator="\n")
    aw.writerow(["arm", "instance", "rmsd_cut", "rmsds"])
    # Instances whose receptor is not the deposited structure near the
    # ligand. exclusions.py decides this by one rule applied to all 210,
    # written before the scores were looked at; excluded.tsv records why.
    dropped = set()
    if os.path.exists("excluded.tsv"):
        dropped = {l.split("\t")[1]
                   for l in open("excluded.tsv", encoding="utf-8").read()
                   .splitlines()[1:] if "\t" in l}
    counts = {}
    hits = {}
    total = len(rows) - 1          # instances attempted, not answered
    for r in rows[1:]:
        inst = r[h["ref_file"]][:-4]
        if inst in dropped:
            continue
        cut = float(r[h["rmsd_cut_A"]])
        ref = reference(inst, tmp)
        if not os.path.exists(ref):
            continue
        for prog, arm, pat in ARMS:
            f = pat % inst
            if not os.path.exists(f) or os.path.getsize(f) == 0:
                continue
            vals = rmsds(ref, plain(f, tmp))
            if not vals:
                w.writerow([r[0], inst, prog, arm, 0, "", "", cut, "", ""])
                continue
            t1, bst = vals[0], min(vals)
            # Three decimals, not two: the hit test uses the full value, so
            # an RMSD of 2.0012 printed as "2.00" beside a miss flag reads as
            # a scoring error to anyone checking the file. Two rows did.
            w.writerow([r[0], inst, prog, arm, len(vals), "%.3f" % t1,
                        "%.3f" % bst, cut, int(t1 <= cut), int(bst <= cut)])
            aw.writerow([arm, inst, cut,
                         ",".join("%.3f" % v for v in vals)])
            k = (prog, arm)
            hits.setdefault(k, {})[inst] = (t1 <= cut, bst <= cut)
            c = counts.setdefault(k, [0, 0, 0])
            c[0] += 1
            c[1] += t1 <= cut
            c[2] += bst <= cut
    out.close()
    allout.close()
    shutil.rmtree(tmp, ignore_errors=True)
    total -= len(dropped)
    if dropped:
        print("excluded %d instances (excluded.tsv); benchmark is %d"
              % (len(dropped), total))
    report(counts, hits, total)
    return 0


def report(counts, hits, total):
    """Three views, because the first one on its own is misleading.

    Dividing hits by the number of poses a program managed to produce rewards
    the program that refuses the hard cases: Glide SP answers 169 of 210 and
    RxDock 198, so SP's per-answer rate is flattered by the 41 it declined.
    A docking program asked for a pose and returning none has failed, so the
    second view divides by every instance attempted. The third compares only
    instances every arm answered, which is the one like-for-like number.
    """
    print("%-8s %-9s %5s %8s %9s %8s %9s"
          % ("program", "arm", "n", "top1/n", "top1/all", "bestN/n", "bestN/all"))
    for (prog, arm), c in sorted(counts.items()):
        print("%-8s %-9s %5d %7.1f%% %8.1f%% %7.1f%% %8.1f%%"
              % (prog, arm, c[0], 100.0 * c[1] / c[0], 100.0 * c[1] / total,
                 100.0 * c[2] / c[0], 100.0 * c[2] / total))
    # 0.75, not 0.9: Glide SP answers 80% of instances and is the arm the
    # comparison is most about, so a 0.9 cut would drop it. The only thing
    # this is meant to exclude is an arm still mid-run -- XP sat at 28% while
    # this was first written. shortcut: a run that genuinely answered under
    # 75% would be dropped too; once every arm has finished, compare the
    # intersection of all of them instead.
    full = [k for k, v in hits.items() if len(v) >= 0.75 * total]
    if len(full) < 2:
        return
    common = set.intersection(*[set(hits[k]) for k in full])
    if not common:
        return
    print("\ncommon subset, arms answering >=75%% of instances: n = %d"
          % len(common))
    for k in sorted(full):
        t = sum(hits[k][i][0] for i in common)
        b = sum(hits[k][i][1] for i in common)
        print("%-8s %-9s %7.1f%% %8.1f%%"
              % (k[0], k[1], 100.0 * t / len(common), 100.0 * b / len(common)))
    thin = sorted(set(hits) - set(full))
    if thin:
        print("excluded as incomplete: "
              + ", ".join("%s %s (n=%d)" % (p, a, len(hits[(p, a)]))
                          for p, a in thin))


if __name__ == "__main__":
    sys.exit(main())
