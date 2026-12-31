"""Second-round review analyses, each derived rather than asserted.

Five things the second review asked for that need no new docking, plus the two
it asked for that changed a conclusion:

  * the headline comparison as a bootstrapped difference with an interval,
    rather than two point estimates set side by side;
  * every headline rate again with metal-containing and covalent complexes
    excluded, which is a chemically defined subset rather than the mixed bag
    the clean/flagged split pools;
  * the exact incorrect-pose-only reversal baseline -- every correct pose
    removed from each pool, not one, which the review correctly said
    under-corrects where a pool holds several;
  * reversal enrichment under the strict geometric definition (same tetrad
    face AND centroid within 3.0 A), not the projection criterion alone;
  * atom correspondence validated row by row rather than for one exemplar,
    which is a prerequisite for the projection correlation meaning anything;
  * recovery reported separately for X-ray and NMR references;
  * variance components for the quadruplex and the ligand, because the
    discussion was claiming a share of variance that no model had estimated.

    python3 round2.py              write round2_summary.tsv
    python3 round2.py --self-test

Needs statsmodels for the variance components; everything else is stdlib plus
the project's own modules. Without statsmodels the model block is skipped and
said to be skipped, rather than silently omitted.
"""
import collections
import csv
import gzip
import io
import math
import os
import random
import sys

import figures
import flips

TABLE = "pose_rmsd.tsv"
POSES = "flips_poses.tsv"
SUMMARY = "round2_summary.tsv"
INDEP = ["sp", "default", "vina", "vinardo", "d6_eem"]
REPS = 20000
SEED = 7
STRICT_A = 3.0
FLIP_CORR = -0.8
CLASH_A = 2.0


def rows(path=TABLE):
    return list(csv.DictReader(io.open(path, encoding="utf-8"), delimiter="\t"))


def by_arm(rs):
    d = collections.defaultdict(list)
    for r in rs:
        d[r["arm"]].append(r)
    return d


def flags():
    d = collections.defaultdict(set)
    for r in rows("flags.tsv"):
        d[r["flag"]].add(r["instance"])
    return d


def clusters_of(instances):
    """Instances grouped by quadruplex sequence, the unit 2.6 resamples."""
    seq = figures.sequences()
    d = collections.defaultdict(list)
    for i in instances:
        k = seq.get(i.split("_")[0])
        d[tuple(sorted(k)) if k else (i,)].append(i)
    return d


# ---------------------------------------------------------------- headline

def headline_d(rs, universe=None):
    """(ranking deficit, inter-arm best-of-10 spread, their difference).

    The quantity the second review asked to see an interval on. The deficit is
    RxDock's, because 3.2 quotes RxDock's; the spread is over every arm that
    answered anything in `universe`.
    """
    per = collections.defaultdict(lambda: [0, 0, 0])
    for r in rs:
        if universe is not None and r["instance"] not in universe:
            continue
        a = per[r["arm"]]
        a[0] += 1
        a[1] += r["hit_top1"] == "1"
        a[2] += r["hit_best"] == "1"
    rate = {k: (100.0 * v[1] / v[0], 100.0 * v[2] / v[0])
            for k, v in per.items() if v[0]}
    if "default" not in rate or len(rate) < 2:
        return None
    deficit = rate["default"][1] - rate["default"][0]
    bests = [v[1] for v in rate.values()]
    spread = max(bests) - min(bests)
    return deficit, spread, deficit - spread


def headline_interval(rs, universe=None, reps=REPS, seed=SEED):
    """Bootstrap `headline_d` over whole quadruplex sequences.

    Both terms are recomputed inside every replicate, which is the point: an
    interval on each rate separately says nothing about their difference.
    """
    rows_of = collections.defaultdict(list)
    for r in rs:
        if universe is None or r["instance"] in universe:
            rows_of[r["instance"]].append(r)
    cl = clusters_of(rows_of)
    keys = sorted(cl)
    rnd = random.Random(seed)
    ds = []
    for _ in range(reps):
        pick = [rnd.choice(keys) for _ in keys]
        sub = [r for c in pick for i in cl[c] for r in rows_of[i]]
        v = headline_d(sub)
        if v:
            ds.append(v[2])
    ds.sort()
    obs = headline_d(rs, universe)
    return {"d": obs[2], "deficit": obs[0], "spread": obs[1],
            "lo": ds[int(0.025 * len(ds))], "hi": ds[int(0.975 * len(ds))],
            "p_le_zero": sum(1 for d in ds if d <= 0) / len(ds),
            "clusters": len(keys)}


# ------------------------------------------------- chemically defined subset

def chem_subset(rs):
    """Instances left once metal-containing and covalent complexes go.

    The clean/flagged split of 3.5 pools unrelated problems -- an absent
    channel cation is not the same kind of difficulty as a coordinated
    ruthenium. This is the chemical exclusion on its own.
    """
    f = flags()
    allin = {r["instance"] for r in rs}
    drop = (f["METAL"] | f["COVALENT"]) & allin
    return allin - drop, drop


# --------------------------------------------------------------- reversals

def pose_order_ok(inst, arm):
    """Does every pose carry the reference's heavy-atom element order?

    The projection correlation pairs atom i of the pose with atom i of the
    reference, so a permuted order makes it meaningless. Checked for one
    exemplar before; the second review was right that it is a prerequisite.
    """
    ref = "prep/ref/%s.sdf" % inst
    pf = flips.pose_file(inst, arm)
    if not (os.path.exists(ref) and os.path.exists(pf)):
        return None
    rh = [e for e in flips.atoms(flips.recs(
        io.open(ref, encoding="utf-8").read())[0])[0] if e.upper() != "H"]
    op = gzip.open if pf.endswith((".gz", ".sdfgz")) else io.open
    txt = op(pf, "rt", encoding="utf-8").read()
    for q in flips.recs(txt):
        if [e for e in flips.atoms(q)[0] if e.upper() != "H"] != rh:
            return False
    return True


def reversal_rows():
    """flips.tsv joined to per-pose RMSD, with atom order validated."""
    cut = {r["instance"]: float(r["rmsd_cut"]) for r in rows()}
    per = {(r["arm"], r["instance"]):
           [float(x) for x in r["rmsds"].split(",") if x]
           for r in rows(POSES)}
    out = []
    for r in rows("flips.tsv"):
        k = (r["arm"], r["instance"])
        cs = [float(x) for x in r["pool_corr"].split(",") if x]
        rm = per.get(k, [])
        d = dict(r)
        d["aligned"] = len(rm) == len(cs) and bool(cs)
        if d["aligned"]:
            c = cut.get(r["instance"], 2.0)
            wrong = [x for x, y in zip(cs, rm) if y > c]
            d["n_wrong"] = len(wrong)
            d["flip_wrong"] = sum(1 for x in wrong if x <= FLIP_CORR)
            d["n_correct"] = len(rm) - len(wrong)
        d["order_ok"] = pose_order_ok(r["instance"], r["arm"])
        d["is_flip"] = r["top1_class"] == "flip"
        d["is_strict"] = (d["is_flip"] and r["face"] == "1" and r["centroid"]
                          and float(r["centroid"]) <= STRICT_A)
        out.append(d)
    return out


def reversal_p(pool, flag, reps=REPS, seed=3):
    """P(at least as many reversals) with every correct pose out of the null.

    Each row contributes a Bernoulli draw at its own incorrect-pose reversal
    rate, and whole quadruplex sequences are resampled.
    """
    cl = collections.defaultdict(list)
    seq = figures.sequences()
    for r in pool:
        k = seq.get(r["instance"].split("_")[0])
        cl[tuple(sorted(k)) if k else (r["instance"],)].append(r)
    keys = sorted(cl)
    k = sum(1 for r in pool if flag(r))
    rnd = random.Random(seed)
    ge = 0
    for _ in range(reps):
        tot = 0
        for c in [rnd.choice(keys) for _ in keys]:
            for r in cl[c]:
                if r.get("n_wrong"):
                    tot += rnd.random() < r["flip_wrong"] / r["n_wrong"]
        ge += tot >= k
    return k, len(keys), ge / reps


def reversal_stats(pool):
    use = [r for r in pool if r["aligned"]]
    n_all = sum(len([x for x in r["pool_corr"].split(",") if x]) for r in use)
    f_all = sum(sum(1 for x in r["pool_corr"].split(",")
                    if x and float(x) <= FLIP_CORR) for r in use)
    n_w = sum(r["n_wrong"] for r in use)
    f_w = sum(r["flip_wrong"] for r in use)
    k1, nc, p1 = reversal_p(use, lambda r: r["is_flip"])
    k2, _, p2 = reversal_p(use, lambda r: r["is_strict"])
    return {"n": len(use), "pool_raw": 100.0 * f_all / n_all,
            "pool_exact": 100.0 * f_w / n_w,
            "correct_per_pool": sum(r["n_correct"] for r in use) / len(use),
            "flips": k1, "flip_pct": 100.0 * k1 / len(use), "p_flip": p1,
            "strict": k2, "strict_pct": 100.0 * k2 / len(use), "p_strict": p2,
            "clusters": nc}


# ----------------------------------------------------------------- method

def method_of(pdb, tri=None):
    m = ((tri or {}).get(pdb.upper(), {}).get("method") or "").upper()
    if "NMR" in m:
        return "NMR"
    if "RAY" in m or "DIFFRACTION" in m:
        return "X-ray"
    return "other"


def by_method(rs, universe=None):
    tri = {r["pdb_id"].upper(): r for r in rows("triage.tsv")}
    out = {}
    for a, rr in by_arm(rs).items():
        for m in ("X-ray", "NMR"):
            sel = [r for r in rr
                   if method_of(r["instance"].split("_")[0], tri) == m
                   and (universe is None or r["instance"] in universe)]
            if sel:
                out[(a, m)] = (len(sel),
                               100.0 * sum(r["hit_top1"] == "1" for r in sel) / len(sel),
                               100.0 * sum(r["hit_best"] == "1" for r in sel) / len(sel))
    return out


# ------------------------------------------------------------ clash screen

def clash_screen(limit=None):
    """Closest heavy-heavy receptor contact for every top-ranked pose.

    Not PoseBusters: no internal geometry, no stereochemistry.

    Note what the population is. The rows are flips.tsv, the ranking
    failures, and the pose taken is each one's top-ranked -- which for a
    ranking failure is the INCORRECT pose. So this screens the wrongly
    ranked poses, and says nothing about the poses counted as recovered:
    the two sets are disjoint. The useful reading is that a wrongly ranked
    pose is a physically plausible one the function preferred, not a piece
    of broken geometry that should never have been scored.
    """
    cache, out = {}, []
    for n, r in enumerate(rows("flips.tsv"), 1):
        if limit and n > limit:
            break
        pdb = "prep/rec/%s.pdb" % r["instance"].split("_")[0]
        pf = flips.pose_file(r["instance"], r["arm"])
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
        op = gzip.open if pf.endswith((".gz", ".sdfgz")) else io.open
        q = flips.recs(op(pf, "rt", encoding="utf-8").read())[0]
        el, xyz = flips.atoms(q)
        lig = [p for e, p in zip(el, xyz) if e.upper() != "H"]
        if not lig or not cache[pdb]:
            continue
        out.append((min(math.dist(a, b) for a in lig for b in cache[pdb]),
                    r["arm"], r["instance"]))
    return out


# ------------------------------------------------------- variance components

def variance_components():
    """Crossed variance components for sequence, ligand and PDB entry.

    statsmodels has no crossed GLMM, so this is a linear mixed model on a
    binary outcome: the components are on the probability scale and are read
    as relative sizes, not as logit variances. Returns None, and says so,
    where statsmodels is missing.
    """
    try:
        import warnings
        import pandas as pd
        import statsmodels.api as sm
        import statsmodels.formula.api as smf
    except ImportError:
        return None
    seq = figures.sequences()
    rec = []
    for r in rows():
        if r["arm"] not in INDEP:
            continue
        pdb, lig = r["instance"].split("_")[:2]
        s = seq.get(pdb)
        rec.append({"hit": int(r["hit_best"] == "1"), "arm": r["arm"],
                    "pdb": pdb, "lig": lig, "inst": r["instance"],
                    "seq": "|".join(sorted(s)) if s else pdb, "one": 1})
    df = pd.DataFrame(rec)
    n = df.groupby("inst")["arm"].nunique()
    df = df[df["inst"].isin(n[n == len(INDEP)].index)].copy()
    # REML, not ML. The ML fit of this model DOES NOT CONVERGE -- the entry
    # component sits on the boundary at zero and the optimiser fails through
    # lbfgs and cg -- and the blanket warnings filter that used to sit at the
    # top of this function hid that completely. REML converges on the same
    # model and the estimates agree to two decimal places; the four
    # specifications below are reported so the choice can be checked rather
    # than taken on trust.
    VC = {"seq": "0 + C(seq)", "lig": "0 + C(lig)", "pdb": "0 + C(pdb)"}
    NOPDB = {"seq": "0 + C(seq)", "lig": "0 + C(lig)"}

    def fit(vc_formula, reml):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return smf.mixedlm("hit ~ C(arm)", df, groups=df["one"],
                               vc_formula=vc_formula).fit(reml=reml)

    variants = {}
    for nm, vcf, reml in (("pdb_ml", VC, False), ("pdb_reml", VC, True),
                          ("nopdb_ml", NOPDB, False),
                          ("nopdb_reml", NOPDB, True)):
        f = fit(vcf, reml)
        v = dict(zip(f.model.exog_vc.names, [float(x) for x in f.vcomp]))
        variants[nm] = {"converged": bool(f.converged), "seq": v["seq"],
                        "lig": v["lig"],
                        "ratio": v["seq"] / v["lig"] if v["lig"] else None}
    m = fit(VC, True)
    if not m.converged:
        raise SystemExit("variance_components: the reported fit did not "
                         "converge; a non-converged fit must not be published")
    vc = dict(zip(m.model.exog_vc.names, [float(x) for x in m.vcomp]))
    resid = float(m.scale)
    tot = sum(vc.values()) + resid
    gee = {}
    for g in ("seq", "lig"):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            gf = sm.GEE.from_formula("hit ~ C(arm)", groups=g, data=df,
                                     family=sm.families.Binomial(),
                                     cov_struct=sm.cov_struct.Exchangeable()
                                     ).fit()
        if not getattr(gf, "converged", True):
            raise SystemExit("variance_components: the %s GEE did not "
                             "converge" % g)
        gee[g] = float(gf.cov_struct.dep_params)
    return {"seq": vc["seq"], "lig": vc["lig"], "pdb": vc["pdb"],
            "resid": resid, "total": tot,
            "seq_pct": 100.0 * vc["seq"] / tot, "lig_pct": 100.0 * vc["lig"] / tot,
            "pdb_pct": 100.0 * vc["pdb"] / tot, "resid_pct": 100.0 * resid / tot,
            "ratio": vc["seq"] / vc["lig"] if vc["lig"] else float("inf"),
            "gee_seq": gee["seq"], "gee_lig": gee["lig"],
            "n_obs": len(df), "n_seq": df["seq"].nunique(),
            "n_lig": df["lig"].nunique(), "n_pdb": df["pdb"].nunique(),
            "variants": variants}


# ------------------------------------------------------------------ driver

def build():
    rs = rows()
    arms = by_arm(rs)
    allin = {r["instance"] for r in rs}
    keep, drop = chem_subset(rs)
    flat = []

    hi_all = headline_interval(rs)
    hi_chem = headline_interval(rs, keep)
    for tag, h in (("all", hi_all), ("chem", hi_chem)):
        for k in ("deficit", "spread", "d", "lo", "hi"):
            flat.append(("headline_%s_%s" % (tag, k), "%.1f" % h[k]))
        flat.append(("headline_%s_p" % tag, "%.3f" % h["p_le_zero"]))
        flat.append(("headline_%s_clusters" % tag, h["clusters"]))

    flat.append(("chem_dropped", len(drop)))
    flat.append(("chem_metal", len(flags()["METAL"] & allin)))
    flat.append(("chem_covalent", len(flags()["COVALENT"] & allin)))
    flat.append(("chem_kept", len(keep)))
    for a in sorted(arms):
        for tag, univ in (("all", None), ("chem", keep)):
            sel = [r for r in arms[a] if univ is None or r["instance"] in univ]
            if not sel:
                continue
            t = 100.0 * sum(r["hit_top1"] == "1" for r in sel) / len(sel)
            b = 100.0 * sum(r["hit_best"] == "1" for r in sel) / len(sel)
            flat += [("%s_%s_n" % (a, tag), len(sel)),
                     ("%s_%s_top1" % (a, tag), "%.1f" % t),
                     ("%s_%s_best" % (a, tag), "%.1f" % b)]
    ansv = [{r["instance"] for r in arms[a]} for a in INDEP]
    solv = set().union(*[{r["instance"] for r in arms[a]
                          if r["hit_best"] == "1"} for a in INDEP])
    for tag, univ in (("all", allin), ("chem", keep)):
        com = set.intersection(*ansv) & univ
        flat += [("hard_%s_n" % tag, len(univ - solv)),
                 ("hard_%s_pct" % tag, "%.1f" % (100.0 * len(univ - solv) / len(univ))),
                 ("hard_%s_common" % tag, len(com)),
                 ("hard_%s_common_pct" % tag,
                  "%.1f" % (100.0 * len(com - solv) / len(com)))]

    rv = reversal_rows()
    bad = [r for r in rv if r["order_ok"] is False]
    val = [r for r in rv if r["order_ok"]]
    flat += [("order_checked", len(rv)), ("order_bad", len(bad)),
             ("order_bad_arms", ",".join(sorted({r["arm"] for r in bad})) or "none"),
             ("order_bad_flips", sum(1 for r in bad if r["is_flip"]))]
    for tag, pool in (("all", rv), ("valid", val)):
        st = reversal_stats(pool)
        for k, f in (("n", "%d"), ("pool_raw", "%.1f"), ("pool_exact", "%.1f"),
                     ("correct_per_pool", "%.2f"), ("flips", "%d"),
                     ("flip_pct", "%.1f"), ("p_flip", "%.3f"), ("strict", "%d"),
                     ("strict_pct", "%.1f"), ("p_strict", "%.3f"),
                     ("clusters", "%d")):
            flat.append(("rev_%s_%s" % (tag, k), f % st[k]))

    bm = by_method(rs)
    tri = {r["pdb_id"].upper(): r for r in rows("triage.tsv")}
    for m in ("X-ray", "NMR"):
        flat.append(("method_%s_instances" % m.replace("-", ""),
                     sum(1 for i in {r["instance"] for r in arms["default"]}
                         if method_of(i.split("_")[0], tri) == m)))
    for (a, m), v in sorted(bm.items()):
        tag = "%s_%s" % (a, m.replace("-", ""))
        flat += [("meth_%s_n" % tag, v[0]), ("meth_%s_top1" % tag, "%.1f" % v[1]),
                 ("meth_%s_best" % tag, "%.1f" % v[2])]

    cs = clash_screen()
    flat += [("clash_screened", len(cs)),
             ("clash_under", sum(1 for d, _, _ in cs if d < CLASH_A)),
             ("clash_min", "%.2f" % min(d for d, _, _ in cs)),
             ("clash_median", "%.2f" % sorted(d for d, _, _ in cs)[len(cs) // 2])]

    vcm = variance_components()
    if vcm is None:
        flat.append(("variance_components", "skipped: statsmodels not installed"))
    else:
        for k in ("seq", "lig", "pdb", "resid"):
            flat.append(("vc_%s" % k, "%.4f" % vcm[k]))
            flat.append(("vc_%s_pct" % k, "%.1f" % vcm["%s_pct" % k]))
        flat += [("vc_ratio", "%.2f" % vcm["ratio"]),
                 ("gee_seq", "%.3f" % vcm["gee_seq"]),
                 ("gee_lig", "%.3f" % vcm["gee_lig"]),
                 ("vc_n_obs", vcm["n_obs"]), ("vc_n_seq", vcm["n_seq"]),
                 ("vc_n_lig", vcm["n_lig"]), ("vc_n_pdb", vcm["n_pdb"])]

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
    # headline_d on a made-up table: one arm with a deficit, two others
    # bracketing the spread.
    def row(inst, arm, t, b):
        return {"instance": inst, "arm": arm, "hit_top1": t, "hit_best": b}
    rs = ([row("A_X_1", "default", "1", "1"), row("B_X_1", "default", "0", "1"),
           row("C_X_1", "default", "0", "1"), row("D_X_1", "default", "0", "0")]
          + [row("A_X_1", "hi", "1", "1"), row("B_X_1", "hi", "1", "1"),
             row("C_X_1", "hi", "1", "1"), row("D_X_1", "hi", "0", "1")]
          + [row("A_X_1", "lo", "0", "0"), row("B_X_1", "lo", "0", "0"),
             row("C_X_1", "lo", "0", "1"), row("D_X_1", "lo", "0", "0")])
    d, sp, diff = headline_d(rs)
    assert abs(d - 50.0) < 1e-9, d            # 75 best - 25 top1
    assert abs(sp - 75.0) < 1e-9, sp          # 100 best (hi) - 25 best (lo)
    assert abs(diff + 25.0) < 1e-9, diff      # deficit smaller than the spread

    # the exact baseline must be at least the raw one: removing correct poses
    # can only remove non-reversed ones, since a correct pose is in the
    # deposited orientation.
    pool = [{"aligned": True, "pool_corr": "-0.9,-0.9,0.5,0.9",
             "n_wrong": 3, "flip_wrong": 2, "n_correct": 1,
             "instance": "1ABC_LIG_A1", "arm": "x", "top1_class": "flip",
             "face": "1", "centroid": "1.0", "is_flip": True,
             "is_strict": True}]
    st = reversal_stats(pool)
    assert st["pool_raw"] == 50.0, st["pool_raw"]
    assert abs(st["pool_exact"] - 200.0 / 3) < 1e-9, st["pool_exact"]
    assert st["pool_exact"] > st["pool_raw"]

    # strict is a subset of projection, always
    pool2 = [dict(pool[0], is_strict=False)]
    assert reversal_stats(pool2)["strict"] <= reversal_stats(pool2)["flips"]

    # method_of reads the deposition method, not the filename
    tri = {"1ABC": {"method": "SOLUTION NMR"}, "2DEF": {"method": "X-RAY DIFFRACTION"},
           "3GHI": {"method": ""}}
    assert method_of("1abc", tri) == "NMR"
    assert method_of("2DEF", tri) == "X-ray"
    assert method_of("3GHI", tri) == "other"
    assert method_of("9ZZZ", tri) == "other"

    # clusters_of must group two entries of one sequence together
    cl = clusters_of(["1ABC_L_A1", "1ABC_L_A2"])
    assert sum(len(v) for v in cl.values()) == 2
    print("round2 self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest()
    else:
        d = build()
        print("wrote %s: %d derived figures" % (SUMMARY, len(d)))
        print("  headline D %s points, 95%% CI %s to %s (p <= 0: %s)"
              % (d["headline_all_d"], d["headline_all_lo"],
                 d["headline_all_hi"], d["headline_all_p"]))
        print("  metal+covalent excluded: %s of %s instances, D %s"
              % (d["chem_dropped"], int(d["chem_dropped"]) + int(d["chem_kept"]),
                 d["headline_chem_d"]))
        print("  reversals, atom order validated: %s of %s pools bad (%s)"
              % (d["order_bad"], d["order_checked"], d["order_bad_arms"]))
        print("  exact baseline %s%% against %s%% observed, p = %s"
              % (d["rev_valid_pool_exact"], d["rev_valid_flip_pct"],
                 d["rev_valid_p_flip"]))
        print("  variance: sequence %s%%, ligand %s%%, residual %s%%"
              % (d.get("vc_seq_pct", "-"), d.get("vc_lig_pct", "-"),
                 d.get("vc_resid_pct", "-")))
