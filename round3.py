"""The third review's two analytical corrections.

Both are re-derivations of quantities already in the paper, under a stricter
definition the reviewer asked for. Neither needs new docking.

1. The headline difference on a COMMON denominator. 3.2's rates use each
   arm's own answered instances, so the ranking deficit and the inter-arm
   spread are measured on different populations and the difference between
   them is not quite the quantity it is read as. Two honest fixes: restrict
   to the instances every arm answered, or keep all 206 and count an
   unanswered instance as a failure, which is what a user of the program
   experiences. Both are reported.

2. The strict reversal null on MATCHED geometry. 3.8's strict statistic
   requires a reversed pose to sit on the same tetrad face AND move its
   centroid less than 3.0 A, but the baseline pool it is tested against
   holds every incorrect pose regardless of face or displacement. Observed
   and null therefore count different events. This recomputes the null over
   only those incorrect poses that would themselves satisfy the strict
   criteria, so the comparison is like for like.

Run:  python3 round3.py            python3 round3.py --self-test
"""
import collections
import io
import random
import sys

import round2

SUMMARY = "round3_summary.tsv"
REPS = round2.REPS
SEED = 17


# ------------------------------------------------- 1. common denominator

def common_universe(rs):
    """Instances every arm answered.

    Not the same set as the chemical subset of 3.3, which also has 164
    members; the two overlap in 139. The coincidence is worth stating
    because a reader meeting "164" twice will assume one set.
    """
    per = collections.defaultdict(set)
    for r in rs:
        per[r["arm"]].add(r["instance"])
    return set.intersection(*per.values()) if per else set()


def filled_rows(rs):
    """Every arm given a row for every instance, absent ones as failures.

    An arm that could not parse a receptor returns no row, and dropping
    those instances flatters it: the instance was still put to it. This is
    the denominator a user sees.
    """
    per = collections.defaultdict(set)
    allin = set()
    for r in rs:
        per[r["arm"]].add(r["instance"])
        allin.add(r["instance"])
    out = list(rs)
    for arm, seen in per.items():
        for inst in sorted(allin - seen):
            out.append({"instance": inst, "arm": arm,
                        "hit_top1": "0", "hit_best": "0"})
    return out


# -------------------------------------------- 2. strict null, matched pool

def strict_null(pool_rows, reps=REPS, seed=SEED):
    """Reversal rate expected when only strict-eligible poses can count.

    pool_rows: one dict per ranking failure, with
      n_strict  -- incorrect poses in that pool meeting the strict criteria
      n_pool    -- incorrect poses in that pool, all of them
      observed  -- 1 if the top-ranked pose met the strict criteria

    Each pool contributes ONE draw, as the observation does: a pool with
    more poses is not thereby more informative about a single top-ranked
    one, which is the weighting the reviewer objected to.
    """
    pools = [p for p in pool_rows if p["n_pool"] > 0]
    if not pools:
        return None
    exp = sum(p["n_strict"] / float(p["n_pool"]) for p in pools) / len(pools)
    obs = sum(p["observed"] for p in pools) / float(len(pools))
    rnd = random.Random(seed)
    ge = 0
    for _ in range(reps):
        k = sum(1 for p in pools
                if rnd.random() < p["n_strict"] / float(p["n_pool"]))
        if k / float(len(pools)) >= obs:
            ge += 1
    return {"n": len(pools), "expected": 100.0 * exp, "observed": 100.0 * obs,
            "p": (ge + 1) / float(reps + 1)}


def strict_pools():
    """One row per validated ranking failure, with a strict-eligible count.

    A pose is strict-eligible when it is a reversal by correlation AND sits
    on the deposited tetrad face AND moves its centroid no further than
    STRICT_A. That is the test the observed top-ranked pose has to pass, so
    it is the test the null's poses have to pass too. Only incorrect poses
    can enter the null, as in 3.8.
    """
    cut = {r["instance"]: float(r["rmsd_cut"]) for r in round2.rows()}
    per = {(r["arm"], r["instance"]):
           [float(x) for x in r["rmsds"].split(",") if x]
           for r in round2.rows(round2.POSES)}
    out = []
    for r in round2.reversal_rows():
        if not (r["aligned"] and r["order_ok"]):
            continue
        cs = [float(x) for x in r["pool_corr"].split(",") if x]
        fs = r.get("pool_face", "").split(",")
        ds = r.get("pool_centroid", "").split(",")
        rm = per.get((r["arm"], r["instance"]), [])
        if not (len(cs) == len(fs) == len(ds) == len(rm)):
            continue
        c = cut.get(r["instance"], 2.0)
        n_pool = n_strict = 0
        for corr_v, face_v, cen_v, rmsd_v in zip(cs, fs, ds, rm):
            if rmsd_v <= c:
                continue          # a correct pose is not part of the null
            n_pool += 1
            if (corr_v <= round2.FLIP_CORR and face_v == "1" and cen_v
                    and float(cen_v) <= round2.STRICT_A):
                n_strict += 1
        out.append({"n_pool": n_pool, "n_strict": n_strict,
                    "observed": 1 if r["is_strict"] else 0})
    return out


def build():
    rs = round2.rows()
    flat = []

    common = common_universe(rs)
    flat.append(("common_n", len(common)))
    chem = round2.chem_subset(rs)[0]
    flat.append(("common_chem_overlap", len(common & chem)))

    h = round2.headline_interval(rs, common)
    for k in ("deficit", "spread", "d", "lo", "hi"):
        flat.append(("headline_common_%s" % k, "%.1f" % h[k]))
    flat.append(("headline_common_p", "%.3f" % h["p_le_zero"]))
    flat.append(("headline_common_clusters", h["clusters"]))

    fr = filled_rows(rs)
    hf = round2.headline_interval(fr)
    for k in ("deficit", "spread", "d", "lo", "hi"):
        flat.append(("headline_filled_%s" % k, "%.1f" % hf[k]))
    flat.append(("headline_filled_p", "%.3f" % hf["p_le_zero"]))
    flat.append(("headline_filled_clusters", hf["clusters"]))

    sp = strict_pools()
    sn = strict_null(sp)
    flat.append(("strict_matched_n", sn["n"]))
    flat.append(("strict_matched_expected", "%.1f" % sn["expected"]))
    flat.append(("strict_matched_observed", "%.1f" % sn["observed"]))
    flat.append(("strict_matched_p", "%.3f" % sn["p"]))
    flat.append(("strict_matched_hits",
                 sum(p["observed"] for p in sp)))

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
    rs = [{"instance": "a", "arm": "x", "hit_top1": "1", "hit_best": "1"},
          {"instance": "b", "arm": "x", "hit_top1": "0", "hit_best": "1"},
          {"instance": "a", "arm": "y", "hit_top1": "0", "hit_best": "0"}]
    assert common_universe(rs) == {"a"}, common_universe(rs)
    fr = filled_rows(rs)
    assert len(fr) == 4, fr
    added = [r for r in fr if r["instance"] == "b" and r["arm"] == "y"]
    assert added and added[0]["hit_best"] == "0", added

    # a pool whose strict-eligible poses are rare but always chosen must
    # come out significant, and the reverse must not
    hot = [{"n_strict": 1, "n_pool": 10, "observed": 1} for _ in range(20)]
    r = strict_null(hot, reps=2000)
    assert r["p"] < 0.01, r
    cold = [{"n_strict": 9, "n_pool": 10, "observed": 0} for _ in range(20)]
    r2 = strict_null(cold, reps=2000)
    assert r2["p"] > 0.99, r2
    # weighting: one huge pool must not outvote nineteen small ones
    mixed = [{"n_strict": 1, "n_pool": 2, "observed": 0}] + \
            [{"n_strict": 0, "n_pool": 1000, "observed": 0} for _ in range(19)]
    assert strict_null(mixed, reps=500)["expected"] < 5.0
    print("round3 self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest()
        raise SystemExit
    d = build()
    print("  common denominator: %s instances (chemical subset overlaps %s)"
          % (d["common_n"], d["common_chem_overlap"]))
    print("  headline D on it:   %s points, 95%% CI %s to %s"
          % (d["headline_common_d"], d["headline_common_lo"],
             d["headline_common_hi"]))
    print("  unanswered as fail: %s points, 95%% CI %s to %s"
          % (d["headline_filled_d"], d["headline_filled_lo"],
             d["headline_filled_hi"]))
    print("  strict null matched: %s of %s observed (%s%%), expected %s%%,"
          " p %s" % (d["strict_matched_hits"], d["strict_matched_n"],
                     d["strict_matched_observed"],
                     d["strict_matched_expected"], d["strict_matched_p"]))
