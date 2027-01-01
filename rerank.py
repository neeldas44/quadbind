"""Can a stored per-pose quantity rank poses better than the score does?

Exploratory. Every number here is reported as hypothesis-generating: the
headline re-ranking gain does not survive correction for the arms tested,
and two candidate mechanisms for it were tested and failed. Both the
failures and the one withdrawn result are kept, because a reader deciding
whether to build on this needs to know what was already tried.

The unit is the pool: the ten poses one arm produced for one instance. A
term's AUC is the chance that a randomly chosen correct pose in a pool
scores better than a randomly chosen incorrect one IN THE SAME POOL, ties a
half, averaged over pools. Never pooled across instances -- poses of
different complexes sit at different energy offsets, so a pooled AUC would
measure which complexes bind tightly, not which poses are right. Both are
computed so the difference can be seen (auc_pooled_* below).

Terms are chosen inside a leave-one-cluster-out fold, on the training
clusters alone, so the gain is not inflated by having picked the term after
seeing the answer. Candidates are restricted to quantities the program
computed about the pose: i_glide_XP_PoseRank is the rank itself and
i_i_glide_posenum an internal index, and neither is a scoring term.

Writes rerank_summary.tsv. Run: python3 rerank.py
"""
import collections
import csv
import gzip
import io
import math
import os
import random
import re
import sys

import numpy as np
from scipy import stats
from scipy.optimize import linear_sum_assignment

import flips
import round2
import round3
import score_poses

SUMMARY = "rerank_summary.tsv"
TABLE = "pose_rmsd_all.tsv"
REPS = 20000
SEED = 20260101
MINPOOL = 5             # a term must be scorable in this many training pools
CONTACT_A = 4.0
NAXES = 180             # perpendicular axes scanned for pseudo-two-fold symmetry
BIG = 1e6

# Quantities the program computed about the pose. Everything else in a
# Maestro file is bookkeeping or a ligand-state constant.
PHYSICAL = re.compile(r"^(r_i_docking_score$|r_i_glide_|r_glide_|rxdock\.|"
                      r"minimizedAffinity$)")


def pools(path=TABLE):
    """{(arm, instance): (rmsd cutoff, [rmsd per pose])}."""
    out = {}
    for i, line in enumerate(io.open(path, encoding="utf-8")):
        if i:
            arm, inst, cut, rmsds = line.rstrip("\n").split("\t")
            out[(arm, inst)] = (float(cut), [float(x) for x in rmsds.split(",")])
    return out


def records(path):
    if not os.path.exists(path):
        return []
    text = (gzip.open(path, "rt", encoding="utf-8").read()
            if path.endswith(".sdfgz") else io.open(path, encoding="utf-8").read())
    return [r for r in text.split("$$$$") if r.strip()]


def tags(path):
    """Numeric SD tags per pose.

    Maestro writes '>  <r_i_docking_score>  (1) ' -- a field index follows
    the tag name, so a pattern anchored on '>' then a newline matches
    nothing at all in a Glide file and the arm looks as if it stored no
    per-pose scores. It stores forty.
    """
    out = []
    for rec in records(path):
        d = {}
        for m in re.finditer(r"^>\s*<([^>]+)>[^\n]*\n([^\n]*)", rec, re.M):
            try:
                d[m.group(1)] = float(m.group(2).strip())
            except ValueError:
                pass
        out.append(d)
    return out


def auc(good, bad):
    """P(a good value beats a bad one), ties a half. Lower value is better."""
    w = 0.0
    for p in good:
        for n in bad:
            w += 1.0 if p < n else (0.5 if p == n else 0.0)
    return w / (len(good) * len(bad))


def collect(arm, pattern, pl=None):
    """{instance: (cutoff, rmsds, [tag dict per pose])} for one arm."""
    out = {}
    for (a, inst), (cut, rmsds) in (pl or pools()).items():
        if a != arm:
            continue
        tt = tags(pattern % inst)
        if len(tt) == len(rmsds):
            out[inst] = (cut, rmsds, tt)
    return out


def per_pool(rows, only_physical=True):
    """{instance: {term: within-pool AUC}}, computed once rather than per fold."""
    per = {}
    for inst, (cut, rmsds, tt) in rows.items():
        good = [j for j, r in enumerate(rmsds) if r <= cut]
        bad = [j for j, r in enumerate(rmsds) if r > cut]
        if not good or not bad:
            per[inst] = {}
            continue
        d = {}
        for k in set(tt[0]):
            if only_physical and not PHYSICAL.match(k):
                continue
            try:
                v = [tt[j][k] for j in range(len(tt))]
            except KeyError:
                continue
            if len(set(v)) > 1:
                d[k] = auc([v[j] for j in good], [v[j] for j in bad])
        per[inst] = d
    return per


def pooled_auc(rows, term):
    """The WRONG way, kept for comparison: every pose of every instance in
    one ranking, so between-complex energy offsets dominate."""
    good, bad = [], []
    for cut, rmsds, tt in rows.values():
        for j, r in enumerate(rmsds):
            if term in tt[j]:
                (good if r <= cut else bad).append(tt[j][term])
    return auc(good, bad) if good and bad else None


def pick_term(per, train):
    """The term the training clusters alone choose, with its direction.

    Ranked by distance from 0.5, so an inverted term is eligible with the
    sign of its weight flipped.
    """
    floor = max(MINPOOL, 0.5 * sum(1 for i in train if per[i]))
    cand = set()
    for i in train:
        cand |= set(per[i])
    best = None
    for k in sorted(cand):
        vals = [per[i][k] for i in train if k in per[i]]
        if len(vals) < floor:
            continue
        a = sum(vals) / len(vals)
        if best is None or abs(a - 0.5) > best[0]:
            best = (abs(a - 0.5), k, 1.0 if a >= 0.5 else -1.0, a, len(vals))
    return best


def clusters(instances):
    return {k: v for k, v in round2.clusters_of(instances).items() if v}


def loco(rows, groups, keys, per, topk=(1,)):
    """Leave one quadruplex cluster out; choose the term on the rest."""
    base = {k: {} for k in topk}
    cv = {k: {} for k in topk}
    chosen, fallback = {}, 0
    for held in keys:
        train = [i for k in keys if k != held for i in groups[k]]
        sel = pick_term(per, train)
        chosen[held] = sel
        for inst in groups[held]:
            cut, rmsds, tt = rows[inst]
            order_b = list(range(len(rmsds)))       # file order IS program rank
            order_c = order_b
            if sel is not None:
                try:
                    v = [tt[j][sel[1]] * sel[2] for j in range(len(tt))]
                    order_c = sorted(range(len(v)), key=lambda j: v[j])
                except KeyError:
                    fallback += 1
            else:
                fallback += 1
            for k in topk:
                base[k][inst] = any(rmsds[j] <= cut for j in order_b[:k])
                cv[k][inst] = any(rmsds[j] <= cut for j in order_c[:k])
    return base, cv, chosen, fallback


def gain(instances, base, cv):
    n = len(instances)
    return 100.0 * (sum(1 for i in instances if cv[i])
                    - sum(1 for i in instances if base[i])) / n


def cluster_boot(groups, keys, base, cv, reps=REPS, seed=SEED):
    """Percentile interval, resampling whole quadruplex clusters."""
    allin = [i for k in keys for i in groups[k]]
    obs = gain(allin, base, cv)
    rnd = random.Random(seed)
    draws = []
    for _ in range(reps):
        pick = []
        for _ in range(len(keys)):
            pick += groups[keys[rnd.randrange(len(keys))]]
        draws.append(gain(pick, base, cv))
    draws.sort()
    below = sum(1 for x in draws if x <= 0) / reps
    doubled = 2.0 * min(below, 1.0 - below)
    return obs, draws[int(.025 * reps)], draws[int(.975 * reps)], min(1.0, doubled)


def signflip_p(groups, keys, base, cv, reps=REPS, seed=SEED):
    """Two-sided p by cluster sign-flip permutation.

    Doubling a bootstrap tail is not a test: the bootstrap describes where
    the estimate would fall on resampled data, not how often the null would
    produce something this large. Under the null that re-ranking changes
    nothing, the sign of each cluster's paired difference is exchangeable,
    which is what this flips. The price is assuming that difference is
    symmetric about zero under the null; it is weaker than assuming a shape.
    """
    n = sum(len(groups[k]) for k in keys)
    d = [sum(1 for i in groups[k] if cv[i]) - sum(1 for i in groups[k] if base[i])
         for k in keys]
    obs = abs(100.0 * sum(d) / n)
    rnd = random.Random(seed)
    hits = 0
    for _ in range(reps):
        s = sum(x if rnd.random() < 0.5 else -x for x in d)
        if abs(100.0 * s / n) >= obs - 1e-12:
            hits += 1
    return (hits + 1.0) / (reps + 1.0)


def holm(ps):
    """Holm-Bonferroni adjusted p-values, returned in the input order."""
    order = sorted(range(len(ps)), key=lambda i: ps[i])
    out, run = [0.0] * len(ps), 0.0
    for rank, i in enumerate(order):
        run = max(run, (len(ps) - rank) * ps[i])
        out[i] = min(1.0, run)
    return out


def spearman_ci(x, y, groups, keys, reps=5000, seed=SEED):
    """rho with a cluster bootstrap interval, because a p-value alone says
    nothing about how large the association could be."""
    idx = {inst: i for i, inst in enumerate(x[2])} if len(x) == 3 else None
    rho = stats.spearmanr(x[0] if idx else x, y).statistic
    rnd = random.Random(seed)
    draws = []
    for _ in range(reps):
        xs, ys = [], []
        for _ in range(len(keys)):
            for inst in groups[keys[rnd.randrange(len(keys))]]:
                if inst in idx:
                    xs.append(x[0][idx[inst]])
                    ys.append(y[idx[inst]])
        if len(set(xs)) > 1 and len(set(ys)) > 1:
            draws.append(stats.spearmanr(xs, ys).statistic)
    draws.sort()
    return rho, draws[int(.025 * len(draws))], draws[int(.975 * len(draws))]


# ------------------------------------------------------------- geometry

def pdb_heavy(path):
    """Heavy-atom coordinates of a ligand-free receptor."""
    out = []
    for line in io.open(path, encoding="utf-8", errors="replace"):
        if line.startswith(("ATOM  ", "HETATM")):
            el = (line[76:78].strip() or line[12:16].strip()[:1]).upper()
            if el != "H":
                out.append((float(line[30:38]), float(line[38:46]),
                            float(line[46:54])))
    return np.array(out) if out else None


def contacts(rows, arm_pattern, cut=CONTACT_A):
    """{instance: [receptor heavy atoms within cut of each pose]}.

    The receptor must be prep/rec/<PDB>.pdb, which holds no ligand. An
    earlier version of this counted against prep_work/<PDB>/<PDB>_in.mae,
    which is the prepared COMPLEX: the deposited ligand is still in it for
    179 of 184 Glide XP instances, so a pose lying where the real ligand
    lies was scored by its overlap with the answer. That gave AUC 0.818 and
    a gain of 10.9 points, both circular, both withdrawn. The note is here
    because the file name gives no hint of what it contains.
    """
    out = {}
    for inst in sorted(rows):
        rec = "prep/rec/%s.pdb" % inst.split("_")[0]
        if not os.path.exists(rec):
            continue
        rcp = pdb_heavy(rec)
        if rcp is None:
            continue
        counts = []
        for q in flips.load_poses(arm_pattern % inst):
            lig = flips.heavy(*flips.atoms(q))
            if not len(lig):
                counts = []
                break
            d = np.linalg.norm(lig[:, None, :] - rcp[None, :, :], axis=2)
            counts.append(int((d <= cut).sum()))
        if len(counts) == len(rows[inst][1]):
            out[inst] = counts
    return out


def sym_rmsd(elements, xyz, naxes=NAXES):
    """Pseudo-two-fold RMSD about an axis across the ligand's long axis.

    An end-for-end reversal is a 180 degree rotation about some axis
    perpendicular to the long axis. This is the smallest RMSD between the
    ligand and its own image under such a rotation, with atoms paired by a
    linear assignment that forbids pairing different elements. Small means
    the flipped ligand presents nearly the same atoms in nearly the same
    places, so no contact-based energy could separate the two.
    """
    n = len(elements)
    if n < 4:
        return None
    x = xyz - xyz.mean(axis=0)
    u = np.linalg.svd(x, full_matrices=False)[2][0]
    t = np.array([1.0, 0.0, 0.0])
    if abs(u @ t) > 0.9:
        t = np.array([0.0, 1.0, 0.0])
    e1 = t - (t @ u) * u
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)
    forbid = np.array([[0.0 if a == b else BIG for b in elements]
                       for a in elements])
    best = None
    for k in range(naxes):
        th = math.pi * k / naxes
        v = math.cos(th) * e1 + math.sin(th) * e2
        y = 2.0 * np.outer(x @ v, v) - x
        d = np.linalg.norm(x[:, None, :] - y[None, :, :], axis=2)
        r, c = linear_sum_assignment(d + forbid)
        if (forbid[r, c] > 0).any():
            continue
        val = float(np.sqrt((d[r, c] ** 2).mean()))
        if best is None or val < best:
            best = val
    return best


def rgyr(xyz):
    return float(np.sqrt(((xyz - xyz.mean(axis=0)) ** 2).sum(axis=1).mean()))


def reference(inst):
    """(elements, heavy coords) of the deposited ligand, or None."""
    path = "prep/ref/%s.sdf" % inst
    if not os.path.exists(path):
        return None
    el, xyz = flips.atoms(flips.recs(io.open(path, encoding="utf-8").read())[0])
    keep = [i for i, e in enumerate(el) if e.upper() != "H"]
    if len(keep) < 6:
        return None
    return [el[i].upper() for i in keep], xyz[keep]


def pose_corr(inst, pattern, npose):
    """Projection correlation of every pose against the deposited ligand.

    flips.tsv carries this only for the arms' ranking failures, so it is
    recomputed here for every instance, with flips' own reference, axis and
    threshold.
    """
    ref = reference(inst)
    if ref is None:
        return None
    _el, xyz = ref
    centred, axis = flips.long_axis(xyz)
    tref = centred @ axis
    cs = [flips.corr(xyz, flips.heavy(*flips.atoms(q)), axis, tref)
          for q in flips.load_poses(pattern % inst)]
    if len(cs) != npose or any(c is None for c in cs):
        return None
    return cs


def reversal_enrichment(instances, flagged, rates, groups, keys,
                        reps=REPS, seed=SEED):
    """Is a group's reversal count above what its own pools would give?

    Each instance contributes a Bernoulli draw at the reversal rate among
    its own incorrect poses, and whole clusters are resampled, so neither
    the differing pool composition nor the relatedness of instances is
    charged to the result. The plain binomial test this replaces assumed
    both away. Same construction as round2.reversal_p.
    """
    k = sum(1 for i in instances if flagged(i))
    rnd = random.Random(seed)
    ge = 0
    for _ in range(reps):
        tot = 0
        for c in [rnd.choice(keys) for _ in keys]:
            for inst in groups[c]:
                if inst in rates:
                    tot += rnd.random() < rates[inst]
        ge += tot >= k
    return k, ge / reps


# ---------------------------------------------------------------- build

ARMS = [(a, p) for _prog, a, p in score_poses.ARMS]
XP = "glide/dock_xp/%s_lib.sdfgz"
TERMS = ("r_i_docking_score", "r_i_glide_energy", "r_i_glide_evdw",
         "r_i_glide_ecoul", "r_i_glide_emodel")


def _build_ranking():
    pl = pools()
    d = collections.OrderedDict()
    real = []

    # ---- every arm, leave one cluster out
    for arm, pattern in ARMS:
        rows = collect(arm, pattern, pl)
        if not rows:
            d["%s_pools" % arm] = 0
            continue
        groups = clusters(list(rows))
        keys = sorted(groups, key=repr)
        per = per_pool(rows)
        ncand = len(set().union(*([set(per[i]) for i in per] or [set()])))
        base, cv, chosen, _fb = loco(rows, groups, keys, per)
        base, cv = base[1], cv[1]
        obs, lo, hi, doubled = cluster_boot(groups, keys, base, cv)
        p = signflip_p(groups, keys, base, cv)
        n = len(rows)
        d["%s_pools" % arm] = n
        d["%s_clusters" % arm] = len(keys)
        d["%s_candidates" % arm] = ncand
        d["%s_base" % arm] = "%.1f" % (100.0 * sum(base.values()) / n)
        d["%s_cv" % arm] = "%.1f" % (100.0 * sum(cv.values()) / n)
        d["%s_gain" % arm] = "%+.1f" % obs
        d["%s_lo" % arm] = "%+.1f" % lo
        d["%s_hi" % arm] = "%+.1f" % hi
        d["%s_p" % arm] = "%.4f" % p
        d["%s_p_doubled_boot" % arm] = "%.4f" % doubled
        picks = collections.Counter(
            "none" if s is None else s[1] for s in chosen.values())
        d["%s_term" % arm] = picks.most_common(1)[0][0]
        d["%s_term_folds" % arm] = "%d/%d" % (picks.most_common(1)[0][1], len(keys))
        if ncand > 1:
            real.append(arm)
    d["family_n"] = len(real)
    d["family_arms"] = ",".join(real)
    for arm, adj in zip(real, holm([float(d["%s_p" % a]) for a in real])):
        d["%s_holm" % arm] = "%.3f" % adj

    # ---- Glide XP in detail
    rows = collect("xp", XP, pl)
    groups = clusters(list(rows))
    keys = sorted(groups, key=repr)
    per = per_pool(rows)
    base, cv, _ch, _fb = loco(rows, groups, keys, per, topk=(1, 3, 5))
    n = len(rows)
    for k in (1, 3, 5):
        d["xp_top%d_base" % k] = "%.1f" % (100.0 * sum(base[k].values()) / n)
        d["xp_top%d_cv" % k] = "%.1f" % (100.0 * sum(cv[k].values()) / n)
    d["xp_ceiling"] = "%.1f" % (100.0 * sum(
        1 for i in rows if any(r <= rows[i][0] for r in rows[i][1])) / n)
    b1, c1 = base[1], cv[1]

    diffs = [sum(1 for i in groups[k] if c1[i]) - sum(1 for i in groups[k] if b1[i])
             for k in keys]
    d["xp_clusters_changed"] = sum(1 for x in diffs if x)
    d["xp_clusters_gained"] = sum(1 for x in diffs if x > 0)
    d["xp_clusters_lost"] = sum(1 for x in diffs if x < 0)
    jk = sorted(gain([i for kk in keys if kk != k for i in groups[kk]], b1, c1)
                for k in keys)
    d["xp_jackknife_lo"] = "%+.1f" % jk[0]
    d["xp_jackknife_hi"] = "%+.1f" % jk[-1]
    d["xp_jackknife_nonpositive"] = sum(1 for x in jk if x <= 0)

    # ---- the 139 instances shared by the common universe and the chemical subset
    rs = round2.rows()
    shared = round3.common_universe(rs) & round2.chem_subset(rs)[0]
    sub = {i: v for i, v in rows.items() if i in shared}
    g2 = clusters(list(sub))
    k2 = sorted(g2, key=repr)
    p2 = per_pool(sub)
    sb, sc, sch, _f = loco(sub, g2, k2, p2)
    sb, sc = sb[1], sc[1]
    o2, l2, h2, _db = cluster_boot(g2, k2, sb, sc)
    d["xp139_n"] = len(sub)
    d["xp139_clusters"] = len(k2)
    d["xp139_base"] = "%.1f" % (100.0 * sum(sb.values()) / len(sub))
    d["xp139_cv"] = "%.1f" % (100.0 * sum(sc.values()) / len(sub))
    d["xp139_gain"] = "%+.1f" % o2
    d["xp139_lo"] = "%+.1f" % l2
    d["xp139_hi"] = "%+.1f" % h2
    d["xp139_p"] = "%.4f" % signflip_p(g2, k2, sb, sc)
    sp = collections.Counter("none" if s is None else s[1] for s in sch.values())
    d["xp139_term_folds"] = "%d/%d" % (sp.most_common(1)[0][1], len(k2))

    # ---- term by term, within pool and (for contrast) pooled
    mixed = [i for i in rows if per[i]]
    gm, km = clusters(mixed), None
    km = sorted(gm, key=repr)
    rnd = random.Random(SEED)
    for term in TERMS:
        have = [i for i in mixed if term in per[i]]
        if len(have) < MINPOOL:
            continue
        draws = []
        for _ in range(5000):
            vals = [per[i][term] for _ in range(len(km))
                    for i in gm[km[rnd.randrange(len(km))]] if term in per[i]]
            if vals:
                draws.append(sum(vals) / len(vals))
        draws.sort()
        d["auc_%s" % term] = "%.3f" % (sum(per[i][term] for i in have) / len(have))
        d["auc_%s_lo" % term] = "%.3f" % draws[int(.025 * len(draws))]
        d["auc_%s_hi" % term] = "%.3f" % draws[int(.975 * len(draws))]
        d["auc_%s_pools" % term] = len(have)
        pa = pooled_auc(rows, term)
        if pa is not None:
            d["auc_pooled_%s" % term] = "%.3f" % pa
    d["auc_mixed_pools"] = len(mixed)

    # ---- contact count: a negative result, kept
    nc = contacts(rows, XP)
    ca = []
    for inst, counts in nc.items():
        cut, rmsds, _tt = rows[inst]
        good = [j for j, r in enumerate(rmsds) if r <= cut]
        bad = [j for j, r in enumerate(rmsds) if r > cut]
        if good and bad and len(set(counts)) > 1:
            ca.append(auc([-counts[j] for j in good], [-counts[j] for j in bad]))
    hb = {i: rows[i][1][0] <= rows[i][0] for i in nc}
    hc = {i: rows[i][1][max(range(len(c)), key=lambda j: c[j])] <= rows[i][0]
          for i, c in nc.items()}
    gc = clusters(list(nc))
    kc = sorted(gc, key=repr)
    oc, lc, hc_, _dbc = cluster_boot(gc, kc, hb, hc)
    d["contact_n"] = len(nc)
    d["contact_auc"] = "%.3f" % (sum(ca) / len(ca))
    d["contact_auc_pools"] = len(ca)
    d["contact_base"] = "%.1f" % (100.0 * sum(hb.values()) / len(nc))
    d["contact_cv"] = "%.1f" % (100.0 * sum(hc.values()) / len(nc))
    d["contact_gain"] = "%+.1f" % oc
    d["contact_lo"] = "%+.1f" % lc
    d["contact_hi"] = "%+.1f" % hc_
    d["contact_p"] = "%.4f" % signflip_p(gc, kc, hb, hc)
    return d, rows, per, groups, keys, b1, c1


def _build_geometry(d, rows, per, groups, keys, b1, c1):
    """Reversals and ligand symmetry: two proposed mechanisms, both tested."""
    corr = {}
    for inst in sorted(rows):
        cs = pose_corr(inst, XP, len(rows[inst][1]))
        if cs is not None:
            corr[inst] = cs
    d["rev_instances"] = len(corr)
    isflip = lambda i, j: corr[i][j] <= flips.FLIP

    # the energy rule's own pick, so rescued and broken can be named
    he, pick_e = {}, {}
    for inst in corr:
        cut, rmsds, tt = rows[inst]
        try:
            e = [tt[j]["r_i_glide_energy"] for j in range(len(tt))]
        except KeyError:
            continue
        j2 = min(range(len(e)), key=lambda j: e[j])
        he[inst], pick_e[inst] = rmsds[j2] <= cut, j2
    use = sorted(he)
    rescued = [i for i in use if not b1[i] and he[i]]
    broken = [i for i in use if b1[i] and not he[i]]
    npose = sum(len(corr[i]) for i in use)
    nflip = sum(1 for i in use for j in range(len(corr[i])) if isflip(i, j))
    d["rev_pool_rate"] = "%.1f" % (100.0 * nflip / npose)
    d["rev_rescued_n"] = len(rescued)
    d["rev_broken_n"] = len(broken)

    # Only the wrong pose in each pair is free to be a reversal. A rescued
    # instance's new pose and a broken instance's old pose are correct by
    # definition, and a correct pose is not a reversal, so comparing the
    # free cell against those forced ones invents an effect. The comparison
    # is against each instance's own pool instead.
    rates = {}
    for inst in use:
        wrong = [j for j, r in enumerate(rows[inst][1]) if r > rows[inst][0]]
        if wrong:
            rates[inst] = sum(1 for j in wrong if isflip(inst, j)) / len(wrong)
    for name, grp, which in (("rescued", rescued, lambda i: 0),
                             ("broken", broken, pick_e.get)):
        if not grp:
            continue
        g = clusters(grp)
        k = sorted(g, key=repr)
        obs, p = reversal_enrichment(
            grp, lambda i: isflip(i, which(i)), rates, g, k)
        d["rev_%s_flips" % name] = obs
        d["rev_%s_p" % name] = "%.3f" % p

    # The four clusters that lose ground are quoted case by case in S7.5,
    # so the displacement they suffer is derived here rather than copied into
    # the prose by hand.
    disp = []
    for inst in broken:
        cut, rmsds, _tt = rows[inst]
        if isflip(inst, pick_e[inst]):
            disp.append((rmsds[0], rmsds[pick_e[inst]], corr[inst][pick_e[inst]],
                         inst))
    if disp:
        d["rev_broken_flip_n"] = len(disp)
        d["rev_broken_kept_rmsd_hi"] = "%.2f" % max(x[0] for x in disp)
        d["rev_broken_new_rmsd_lo"] = "%.2f" % min(x[1] for x in disp)
        d["rev_broken_new_rmsd_hi"] = "%.2f" % max(x[1] for x in disp)
        d["rev_broken_new_corr_hi"] = "%+.2f" % max(x[2] for x in disp)
        d["rev_broken_flip_instances"] = ",".join(sorted(x[3] for x in disp))

    # ---- ligand pseudo-two-fold symmetry
    sym, symn = {}, {}
    for inst in use:
        ref = reference(inst)
        if ref is None:
            continue
        s = sym_rmsd(*ref)
        if s is not None:
            sym[inst] = s
            symn[inst] = s / rgyr(ref[1])
    vals = sorted(sym.values())
    d["sym_n"] = len(sym)
    d["sym_median"] = "%.2f" % vals[len(vals) // 2]
    vn = sorted(symn.values())
    d["sym_median_norm"] = "%.2f" % vn[len(vn) // 2]

    # does symmetry predict the term's failure on reversals?
    xs, ys, ins, gaps = [], [], [], []
    for inst in use:
        if inst not in symn:
            continue
        cut, rmsds, tt = rows[inst]
        good = [j for j, r in enumerate(rmsds) if r <= cut]
        rev = [j for j, r in enumerate(rmsds) if r > cut and isflip(inst, j)]
        if not good or not rev or "r_i_glide_energy" not in tt[0]:
            continue
        e = [tt[j]["r_i_glide_energy"] for j in range(len(tt))]
        if len(set(e)) == 1:
            continue
        xs.append(symn[inst])
        ys.append(auc([e[j] for j in good], [e[j] for j in rev]))
        gaps.append(min(e[j] for j in rev) - min(e[j] for j in good))
        ins.append(inst)
    gs = clusters(ins)
    ks = sorted(gs, key=repr)
    for label, yy in (("auc", ys), ("gap", gaps)):
        rho, lo, hi = spearman_ci((xs, None, ins), yy, gs, ks)
        d["sym_rho_%s" % label] = "%+.3f" % rho
        d["sym_rho_%s_lo" % label] = "%+.3f" % lo
        d["sym_rho_%s_hi" % label] = "%+.3f" % hi
    d["sym_rho_n"] = len(ins)

    # ---- is the reversed rival the near-degenerate one? paired per instance
    a, b, spread = [], [], []
    for inst in use:
        cut, rmsds, tt = rows[inst]
        if "r_i_glide_energy" not in tt[0]:
            continue
        e = [tt[j]["r_i_glide_energy"] for j in range(len(tt))]
        good = [j for j, r in enumerate(rmsds) if r <= cut]
        rev = [j for j, r in enumerate(rmsds) if r > cut and isflip(inst, j)]
        non = [j for j, r in enumerate(rmsds) if r > cut and not isflip(inst, j)]
        if not (good and rev and non):
            continue
        best = min(e[j] for j in good)
        a.append(min(e[j] for j in rev) - best)
        b.append(min(e[j] for j in non) - best)
        spread.append(max(e) - min(e))
    d["degen_n"] = len(a)
    d["degen_margin_reversed"] = "%+.2f" % float(np.median(a))
    d["degen_margin_other"] = "%+.2f" % float(np.median(b))
    d["degen_p"] = "%.3f" % stats.wilcoxon(a, b).pvalue
    d["degen_spread"] = "%.1f" % float(np.median(spread))
    return d


def build():
    d, rows, per, groups, keys, b1, c1 = _build_ranking()
    d = _build_geometry(d, rows, per, groups, keys, b1, c1)
    with io.open(SUMMARY, "w", encoding="utf-8", newline="\n") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["key", "value"])
        for k, v in d.items():
            w.writerow([k, v])
    return d


def read_summary(path=SUMMARY):
    out = {}
    for i, line in enumerate(io.open(path, encoding="utf-8")):
        if i:
            k, v = line.rstrip("\n").split("\t")
            out[k] = v
    return out


def _selftest():
    # --- AUC, including the tie convention and the inverted case
    assert auc([1.0], [2.0]) == 1.0
    assert auc([2.0], [1.0]) == 0.0
    assert auc([1.0], [1.0]) == 0.5
    assert abs(auc([1.0, 2.0], [2.0, 3.0]) - 0.875) < 1e-12   # 3.5 of 4 pairs

    # --- Holm: the smallest p is multiplied by the family size, and the
    # sequence is monotone
    adj = holm([0.01, 0.04, 0.5])
    assert abs(adj[0] - 0.03) < 1e-12, adj
    assert adj[0] <= adj[1] <= adj[2], adj
    assert holm([0.4, 0.4]) == [0.8, 0.8], holm([0.4, 0.4])

    # --- a pooled AUC can invert a within-pool one. Two instances, each
    # with the correct pose better WITHIN its pool, but sitting at
    # different offsets, so pooling ranks the wrong pose of the tight
    # complex above the right pose of the loose one.
    rows = {"a": (2.0, [1.0, 5.0], [{"t": -10.0}, {"t": -9.0}]),
            "b": (2.0, [1.0, 5.0], [{"t": -2.0}, {"t": -1.0}])}
    per = per_pool(rows, only_physical=False)
    assert per["a"]["t"] == 1.0 and per["b"]["t"] == 1.0, per
    assert pooled_auc(rows, "t") < 1.0, pooled_auc(rows, "t")

    # --- pick_term follows an inverted term with the sign flipped
    inv = {"x": {"bad": 0.1}, "y": {"bad": 0.1}, "z": {"bad": 0.1},
           "w": {"bad": 0.1}, "v": {"bad": 0.1}}
    sel = pick_term(inv, list(inv))
    assert sel[1] == "bad" and sel[2] == -1.0, sel

    # --- a fold must not see its own cluster. 'good' separates poses only
    # inside cluster B, so when B is held out the training clusters cannot
    # know about it and B must not be scored by it.
    rows = {}
    for i in range(6):
        name = "A%d" % i
        rows[name] = (2.0, [5.0, 1.0],
                      [{"good": 0.0, "plain": 0.0}, {"good": 0.0, "plain": -1.0}])
    for i in range(3):
        rows["B%d" % i] = (2.0, [5.0, 1.0],
                           [{"good": 9.0, "plain": 0.0},
                            {"good": -9.0, "plain": 0.0}])
    groups = {("A",): ["A%d" % i for i in range(6)],
              ("B",): ["B%d" % i for i in range(3)]}
    keys = [("A",), ("B",)]
    per = per_pool(rows, only_physical=False)
    _b, _c, chosen, _f = loco(rows, groups, keys, per)
    assert chosen[("B",)] is None or chosen[("B",)][1] != "good", chosen
    # and the A fold, trained on B alone, has nothing else to go on
    assert chosen[("A",)] is None or chosen[("A",)][1] == "good", chosen

    # --- sign-flip p: a difference in one direction in every cluster is
    # as extreme as the test can report; no difference anywhere is p = 1
    g = {i: ["i%d" % i] for i in range(8)}
    k = sorted(g)
    base = {"i%d" % i: False for i in range(8)}
    cv = {"i%d" % i: True for i in range(8)}
    p = signflip_p(g, k, base, cv, reps=4000)
    assert p < 0.02, p
    assert signflip_p(g, k, base, base, reps=500) == 1.0

    # --- and it is not the doubled bootstrap tail: on the same data the
    # bootstrap is the more permissive of the two
    obs, lo, hi, doubled = cluster_boot(g, k, base, cv, reps=4000)
    assert obs == 100.0 and lo == 100.0 and hi == 100.0, (obs, lo, hi)
    assert doubled <= p, (doubled, p)

    # --- symmetry: an exactly flippable chain scores zero, the same chain
    # with one end atom of another element does not, and the measure is
    # linear in the coordinates
    el = ["C"] * 6
    xyz = np.array([[float(i), 0.0, 0.0] for i in range(6)])
    s = sym_rmsd(el, xyz)
    assert s is not None and s < 1e-6, s
    s2 = sym_rmsd(["C"] * 5 + ["N"], xyz)
    assert s2 > 1.0, s2
    assert abs(sym_rmsd(["C"] * 5 + ["N"], xyz * 2.0) - 2.0 * s2) < 1e-6
    assert sym_rmsd(["C"] * 3, np.zeros((3, 3))) is None

    # --- reversal enrichment against a matched null: a group that is
    # always a reversal where its pools rarely are must come out low, and
    # a group that matches its pools must not
    g = {i: ["i%d" % i] for i in range(12)}
    k = sorted(g)
    rates = {"i%d" % i: 0.1 for i in range(12)}
    _n, p_hot = reversal_enrichment(list(rates), lambda i: True, rates, g, k,
                                    reps=3000)
    assert p_hot < 0.01, p_hot
    rates2 = {"i%d" % i: 1.0 for i in range(12)}
    _n, p_cold = reversal_enrichment(list(rates2), lambda i: True, rates2, g, k,
                                     reps=3000)
    assert p_cold > 0.5, p_cold

    print("rerank self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest()
    else:
        d = build()
        print("wrote %s, %d values" % (SUMMARY, len(d)))
