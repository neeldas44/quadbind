"""Re-test every significant claim in PAPER.md allowing for clustering.

Section 3.7 rejected a pooled binomial because four arms docking the same
complexes are not independent trials. The same objection applies to the
pairwise arm comparisons that carry the rest of the paper: 206 instances come
from 123 PDB entries and far fewer distinct quadruplex sequences, and an exact
McNemar test treats all 206 as independent. Where that matters, it makes a
p-value too small.

For each claim this reports the published exact test and a cluster bootstrap
that resamples whole quadruplex sequences, so a sequence contributing several
instances is resampled as a unit. The question is not whether the numbers
shift -- they will -- but whether any conclusion changes.

Run:  python3 stats_audit.py
      python3 stats_audit.py --self-test
"""
import collections
import csv
import io
import sys
from math import comb

import numpy as np

TABLE = "pose_rmsd.tsv"
SUMMARY = []            # (label, b, c, exact p, obs, lo, hi, boot p)
SEQP = [None]           # 3.7 re-clustered by sequence
SEQN = [None]           # how many sequences that clustering used
SEQP_ADJ = [None]       # the same, with the correct pose out of the baseline
GAP = []                # 3.6 receptor-vs-ligand gap: (gap, p, p_seq, p_lig)
WILSON = []             # (arm, n, best, lo, hi, top1, lo, hi)
DECOMP = []             # (arm, n, top1, recoverable, never-retained)
POPUL = []              # (arm, conditional, full-benchmark, common-subset)
THRESH = []             # (arm, [(cut, top1, best), ...])
CLUSTCI = []            # (arm, top1 lo/hi, best lo/hi), resampling sequences
OUT = "stats_summary.tsv"
REPS = 20000
SEED = 7


def rows(path=TABLE):
    return list(csv.DictReader(io.open(path, encoding="utf-8"), delimiter="\t"))


def seq_of(path="triage.tsv"):
    out = {}
    for r in csv.DictReader(io.open(path, encoding="utf-8"), delimiter="\t"):
        raw = (r.get("sequences") or "").strip().upper()
        out[(r.get("pdb_id") or "").upper()] = tuple(sorted(
            {x.strip() for x in raw.replace(";", ",").split(",") if x.strip()}))
    return out


def exact_mcnemar(b, c):
    """Two-sided exact binomial on the discordant pairs."""
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    tail = sum(comb(n, i) for i in range(0, k + 1)) / float(2 ** n)
    return min(1.0, 2 * tail)


def paired(rs, a1, a2, col, subset=None):
    """(instance, win_a1, win_a2) over instances both arms answered."""
    def grab(key):
        prog, arm = key
        return {r["instance"]: r for r in rs
                if r["program"] == prog and r["arm"] == arm and r[col] in ("0", "1")}
    A, B = grab(a1), grab(a2)
    both = set(A) & set(B)
    if subset is not None:
        both &= subset
    out = []
    for i in sorted(both):
        x, y = A[i][col] == "1", B[i][col] == "1"
        out.append((i, x, y))
    return out


def cluster_boot(pairs, clusters, reps=REPS, seed=SEED):
    """Bootstrap the paired difference, resampling whole clusters.

    Returns (observed difference in points, 2.5th, 97.5th percentile, p).
    The p-value is the usual bootstrap two-sided one: twice the smaller tail
    mass on the far side of zero.
    """
    by = collections.defaultdict(list)
    for inst, x, y in pairs:
        by[clusters.get(inst.split("_")[0], inst)].append((x, y))
    keys = list(by)
    obs = np.mean([x - y for _, x, y in pairs]) * 100.0
    rng = np.random.default_rng(seed)
    diffs = np.empty(reps)
    for t in range(reps):
        xs = []
        for i in rng.integers(0, len(keys), len(keys)):
            xs.extend(by[keys[i]])
        diffs[t] = np.mean([x - y for x, y in xs]) * 100.0
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    p = 2 * min((diffs <= 0).mean(), (diffs >= 0).mean())
    return obs, lo, hi, min(1.0, p), len(keys)


def rate_boot(hits, clusters, reps=REPS, seed=SEED):
    """Percentile interval for one arm's rate, resampling whole sequences.

    The Wilson interval treats the instances as independent, which 2.6 argues
    they are not: 206 instances come from far fewer quadruplex sequences. This
    is the same rate with the dependence allowed for, so the two can be
    reported side by side and the reader can see what independence was buying.

    hits is [(instance, 0/1)].
    """
    by = collections.defaultdict(list)
    for inst, h in hits:
        by[clusters.get(inst.split("_")[0], inst)].append(h)
    keys = list(by)
    rng = np.random.default_rng(seed)
    out = np.empty(reps)
    for t in range(reps):
        xs = []
        for i in rng.integers(0, len(keys), len(keys)):
            xs.extend(by[keys[i]])
        out[t] = 100.0 * sum(xs) / len(xs)
    lo, hi = np.percentile(out, [2.5, 97.5])
    return lo, hi, len(keys)


def wilson(k, n, z=1.96):
    """Wilson score interval, which behaves at the small rates seen here."""
    if n == 0:
        return (0.0, 0.0)
    p = k / float(n)
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * ((p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5) / d
    return (100 * max(0.0, c - h), 100 * min(1.0, c + h))


def holm(pairs):
    """Holm-Bonferroni. Returns [(label, p, adjusted, survives)] in input order."""
    order = sorted(range(len(pairs)), key=lambda i: pairs[i][1])
    m = len(pairs)
    adj = [0.0] * m
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, (m - rank) * pairs[i][1])
        adj[i] = min(1.0, run)
    return [(pairs[i][0], pairs[i][1], adj[i], adj[i] < 0.05) for i in range(m)]


def _selftest():
    assert abs(exact_mcnemar(0, 0) - 1.0) < 1e-12
    assert abs(exact_mcnemar(10, 0) - 2 * 0.5 ** 10) < 1e-12
    assert exact_mcnemar(5, 5) == 1.0
    lo, hi = wilson(1, 10)
    assert 0 < lo < 10 < hi < 50, (lo, hi)
    assert wilson(0, 0) == (0.0, 0.0)
    h = holm([("a", 0.01), ("b", 0.04), ("c", 0.5)])
    assert [x[3] for x in h] == [True, False, False], h
    assert abs(h[0][2] - 0.03) < 1e-12
    # a bootstrap over one cluster can only ever return that cluster
    o, lo2, hi2, p, nc = cluster_boot([("1ABC_X_1", True, False)], {"1ABC": "s"}, reps=50)
    assert o == 100.0 and nc == 1 and lo2 == hi2 == 100.0
    print("stats_audit self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest(); raise SystemExit
    _selftest()
    rs = rows()
    seqs = seq_of()
    inst_seq = {}
    for r in rs:
        pdb = r["instance"].split("_")[0].upper()
        inst_seq[pdb] = seqs.get(pdb, (pdb,))
    allinst = {r["instance"] for r in rs}
    print("  %d instances, %d PDB entries, %d distinct sequences"
          % (len(allinst), len({i.split("_")[0] for i in allinst}),
             len(set(inst_seq.values()))))
    print()

    # The clean/flagged split in 3.5 is over these flag types only. OVERSIZE
    # and the rest are not part of it, and including them changes the
    # discordant counts -- an easy way to "find" a discrepancy that is not one.
    SPLIT_FLAGS = {"METAL", "NO_CHANNEL_ION", "AMBIGUOUS_REF", "ASSEMBLY_NEEDED",
                   "MULTI_POSITION", "COVALENT"}
    flagged = {r["instance"] for r in
               csv.DictReader(io.open("flags.tsv", encoding="utf-8"), delimiter="\t")
               if r["flag"] in SPLIT_FLAGS}
    clean = allinst - flagged
    print("  clean/flagged split: %d flagged, %d clean" % (len(flagged & allinst), len(clean)))

    CLAIMS = [
        ("SP vs DOCK 6, best-of-10", ("glide", "sp"), ("dock6", "d6_eem"), "hit_best", None),
        ("RxDock vs DOCK 6, best-of-10", ("rxdock", "default"), ("dock6", "d6_eem"), "hit_best", None),
        ("SP vs XP, best-of-10", ("glide", "sp"), ("glide", "xp"), "hit_best", None),
        ("SP vs RxDock, top-1, clean", ("glide", "sp"), ("rxdock", "default"), "hit_top1", clean),
        ("SP vs RxDock, best-of-10, flagged", ("glide", "sp"), ("rxdock", "default"), "hit_best", flagged),
        ("SP vs SP+NA, best-of-10", ("glide", "sp"), ("glide", "sp_na"), "hit_best", None),
        ("SP vs RxDock, best-of-10", ("glide", "sp"), ("rxdock", "default"), "hit_best", None),
    ]
    print("  %-36s %10s %9s %22s %8s" % ("claim", "discordant", "exact p",
                                          "clustered 95% CI (pts)", "boot p"))
    res = []
    for label, a1, a2, col, sub in CLAIMS:
        pr = paired(rs, a1, a2, col, sub)
        b = sum(1 for _, x, y in pr if x and not y)
        c = sum(1 for _, x, y in pr if y and not x)
        pe = exact_mcnemar(b, c)
        obs, lo, hi, pb, nc = cluster_boot(pr, inst_seq)
        res.append((label, pe, pb))
        SUMMARY.append((label, b, c, pe, obs, lo, hi, pb))
        print("  %-36s %5d:%-4d %9.4f   %+6.1f [%+6.1f,%+6.1f] %8.3f"
              % (label, b, c, pe, obs, lo, hi, pb))
    print()
    print("  clusters resampled: %d distinct sequences" % nc)
    print()
    print("  Holm-Bonferroni over these %d comparisons, on the exact p-values:" % len(res))
    for lab, p, adj, ok in holm([(l, p) for l, p, _ in res]):
        print("    %-36s p = %-8.4f adj = %-8.4f %s"
              % (lab, p, adj, "survives" if ok else "does NOT survive"))

    # ---- 3.1: every arm against the leader, at both steps, clustered
    ALL = [("glide", "sp"), ("glide", "sp_na"), ("glide", "xp"), ("glide", "xp_na"),
           ("rxdock", "default"), ("smina", "vina"), ("smina", "vinardo"),
           ("smina", "vina_tight"), ("smina", "vinardo_tight"),
           ("dock6", "d6_eem"), ("dock6", "d6_gbsa")]
    NAME = {("glide", "sp"): "Glide SP", ("glide", "sp_na"): "Glide SP+NA",
            ("glide", "xp"): "Glide XP", ("glide", "xp_na"): "Glide XP+NA",
            ("rxdock", "default"): "RxDock", ("smina", "vina"): "Vina",
            ("smina", "vinardo"): "Vinardo", ("smina", "vina_tight"): "Vina tight",
            ("smina", "vinardo_tight"): "Vinardo tight",
            ("dock6", "d6_eem"): "DOCK 6 grid", ("dock6", "d6_gbsa"): "DOCK 6 GB/SA"}
    for col, label in (("hit_top1", "top-1"), ("hit_best", "best-of-10")):
        best = max(ALL, key=lambda a: np.mean(
            [r[col] == "1" for r in rs
             if (r["program"], r["arm"]) == a and r[col] in ("0", "1")]))
        print()
        print("  3.1 at %s: every arm against the leader, %s" % (label, NAME[best]))
        print("  %-16s %10s %9s %22s %8s %s"
              % ("arm", "discordant", "exact p", "clustered 95% CI (pts)",
                 "boot p", "verdict changes?"))
        got = []
        for a in ALL:
            if a == best:
                continue
            pr = paired(rs, best, a, col)
            b = sum(1 for _, x, y in pr if x and not y)
            cc = sum(1 for _, x, y in pr if y and not x)
            pe = exact_mcnemar(b, cc)
            obs, lo, hi, pb, _ = cluster_boot(pr, inst_seq)
            flip = ("YES" if (pe < 0.05) != (pb < 0.05) else "")
            got.append((NAME[a], pe, pb))
            print("  %-16s %5d:%-4d %9.4f   %+6.1f [%+6.1f,%+6.1f] %8.3f  %s"
                  % (NAME[a], b, cc, pe, obs, lo, hi, pb, flip))
        sig_e = sum(1 for _, pe, _ in got if pe < 0.05)
        sig_b = sum(1 for _, _, pb in got if pb < 0.05)
        print("    separable from the leader: %d of %d by the exact test, "
              "%d of %d once clustered" % (sig_e, len(got), sig_b, len(got)))

    # ---- 3.1's explicit claim: each leader separable from all nine others
    print()
    print("  3.1 claim: 'each is separable from all nine remaining settings'")
    for lead in (("glide", "sp"), ("rxdock", "default")):
        others = [a for a in ALL if a != lead]
        ok_e = ok_b = 0
        fails_e, fails_b = [], []
        for a in others:
            pr = paired(rs, lead, a, "hit_best")
            b = sum(1 for _, x, y in pr if x and not y)
            cc = sum(1 for _, x, y in pr if y and not x)
            pe = exact_mcnemar(b, cc)
            _, _, _, pb, _ = cluster_boot(pr, inst_seq)
            if pe < 0.05:
                ok_e += 1
            else:
                fails_e.append(NAME[a])
            if pb < 0.05:
                ok_b += 1
            else:
                fails_b.append(NAME[a])
        print("    %-10s separable from %d of %d by the exact test; not from: %s"
              % (NAME[lead], ok_e, len(others), ", ".join(fails_e) or "none"))
        print("    %-10s separable from %d of %d once clustered;    not from: %s"
              % ("", ok_b, len(others), ", ".join(fails_b) or "none"))

    # ---- 3.7 re-clustered by SEQUENCE, not by complex
    try:
        import flips
        frows = list(csv.DictReader(io.open("flips.tsv", encoding="utf-8"), delimiter="\t"))
        # Two pool baselines, and the difference between them is the result.
        # drop=0 counts every retained pose; drop=1 removes one per row,
        # because every row here is a ranking failure and therefore has at
        # least one correct pose in its pool. A correct pose is in the
        # deposited orientation and so is counted as "same", which pads the
        # denominator and makes the enrichment easier to show than it is.
        for drop in (0, 1):
            by = collections.defaultdict(list)
            for r in frows:
                key = inst_seq.get(r["instance"].split("_")[0].upper(), r["instance"])
                by[key].append((r["top1_class"] == "flip",
                                int(r["n_flip_pool"])
                                / float(max(1, int(r["n_poses"]) - drop))))
            keys = list(by)
            obs = sum(1 for v in by.values() for f, _ in v if f)
            total = sum(len(v) for v in by.values())
            rng = np.random.default_rng(SEED)
            ge = 0
            for _ in range(REPS):
                hit = cnt = 0
                for i in rng.integers(0, len(keys), len(keys)):
                    for _f, pr_ in by[keys[i]]:
                        hit += rng.random() < pr_
                        cnt += 1
                if hit * total / float(cnt) >= obs:
                    ge += 1
            if drop:
                SEQP_ADJ[0] = ge / float(REPS)
            else:
                SEQP[0] = ge / float(REPS)
        print()
        print("  3.8 reversal preference, resampling %d distinct SEQUENCES "
              "rather than %d complexes:"
              % (len(keys), len({r["instance"] for r in frows})))
        print("    p = %.3f counting every retained pose in the baseline"
              % SEQP[0])
        print("    p = %.3f with one assumed-correct pose removed per row"
              % SEQP_ADJ[0])
        SEQN[0] = len(keys)

    except Exception as e:
        print("  3.7 recheck skipped: %s" % e)

    # ---- Wilson intervals on the headline rates
    print()
    print("  Headline rates with 95% Wilson intervals")
    print("  %-16s %6s %18s %18s" % ("arm", "n", "best-of-10", "top-1"))
    for a in ALL:
        v = [r for r in rs if (r["program"], r["arm"]) == a and r["hit_best"] in ("0", "1")]
        n = len(v)
        kb = sum(1 for r in v if r["hit_best"] == "1")
        kt = sum(1 for r in v if r["hit_top1"] == "1")
        lb, hb = wilson(kb, n)
        lt, ht = wilson(kt, n)
        print("  %-16s %6d  %5.1f [%4.1f,%5.1f]  %5.1f [%4.1f,%5.1f]"
              % (NAME[a], n, 100.0 * kb / n, lb, hb, 100.0 * kt / n, lt, ht))
        WILSON.append((NAME[a], n, 100.0 * kb / n, lb, hb, 100.0 * kt / n, lt, ht))

    # ---- what the review asked for: the three components of performance,
    # the three populations an arm can be scored on, and recovery at uniform
    # thresholds. All of it comes out of the same scored table; none of it
    # needs a re-dock.
    _byarm = collections.defaultdict(list)
    for r in rs:
        _byarm[(r["program"], r["arm"])].append(r)
    _all = {r["instance"] for r in rs}
    _common = set.intersection(*[{r["instance"] for r in _byarm[a]} for a in ALL])

    print()
    print("  Where the accuracy goes, on each arm's own denominator")
    print("  %-16s %5s %7s %9s %9s" % ("arm", "n", "top-1", "ranking", "never"))
    for a in ALL:
        v = _byarm[a]
        n = len(v)
        kt = sum(1 for r in v if r["hit_top1"] == "1")
        kb = sum(1 for r in v if r["hit_best"] == "1")
        DECOMP.append((NAME[a], n, 100.0 * kt / n, 100.0 * (kb - kt) / n,
                       100.0 * (n - kb) / n))
        print("  %-16s %5d %6.1f%% %8.1f%% %8.1f%%" % DECOMP[-1])
    print("  'ranking' is recoverable by ranking the ten poses perfectly;")
    print("  'never' had no correct pose among the ten to rank.")

    print()
    print("  The same arms on three populations (top-1 / best-of-10)")
    print("  %-16s %14s %14s %14s"
          % ("arm", "answered", "all %d" % len(_all), "common %d" % len(_common)))
    for a in ALL:
        v = _byarm[a]
        n = len(v)
        kt = sum(1 for r in v if r["hit_top1"] == "1")
        kb = sum(1 for r in v if r["hit_best"] == "1")
        cv = [r for r in v if r["instance"] in _common]
        ct = sum(1 for r in cv if r["hit_top1"] == "1")
        cb = sum(1 for r in cv if r["hit_best"] == "1")
        POPUL.append((NAME[a], 100.0 * kt / n, 100.0 * kb / n,
                      100.0 * kt / len(_all), 100.0 * kb / len(_all),
                      100.0 * ct / len(cv), 100.0 * cb / len(cv)))
        print("  %-16s %6.1f /%6.1f %6.1f /%6.1f %6.1f /%6.1f" % POPUL[-1])

    print()
    print("  Recovery at uniform thresholds, the raised cuts set aside")
    print("  %-16s %13s %13s %13s %13s"
          % ("arm", "1.0 A", "2.0 A", "2.5 A", "3.0 A"))
    for a in ALL:
        v = _byarm[a]
        n = len(v)
        cells = []
        for cut in (1.0, 2.0, 2.5, 3.0):
            t = sum(1 for r in v if float(r["top1_rmsd"]) <= cut)
            b = sum(1 for r in v if float(r["best_rmsd"]) <= cut)
            cells.append((cut, 100.0 * t / n, 100.0 * b / n))
        THRESH.append((NAME[a], cells))
        print("  %-16s %13s %13s %13s %13s"
              % (NAME[a], *["%5.1f/%5.1f" % (t, b) for _, t, b in cells]))

    print()
    print("  Headline rates with the sequence dependence allowed for")
    print("  %-16s %18s %18s" % ("arm", "top-1", "best-of-10"))
    for a in ALL:
        v = _byarm[a]
        tlo, thi, nseq = rate_boot([(r["instance"], r["hit_top1"] == "1") for r in v],
                                   inst_seq)
        blo, bhi, _ = rate_boot([(r["instance"], r["hit_best"] == "1") for r in v],
                                inst_seq)
        CLUSTCI.append((NAME[a], tlo, thi, blo, bhi, nseq))
        print("  %-16s   [%4.1f, %5.1f]    [%4.1f, %5.1f]"
              % (NAME[a], tlo, thi, blo, bhi))

    # ---- the direct receptor-versus-ligand comparison ---------------------
    # 3.6 reports one significant and one non-significant p-value and reads a
    # difference into the pair. That is not what those two tests establish, so
    # the gap between the two group means is tested directly, under the same
    # shuffle, and reported whatever it says.
    try:
        import figures
        _by = figures.load()
        _g, _ps, _pl, _gap, _pgap = figures.difficulty_pairs(_by)
        GAP[:] = [_gap, _pgap, _ps, _pl]
        print()
        print("  3.6 receptor against ligand, tested directly")
        for _lab, _m, _n in _g:
            print("    %-32s %.2f  (%d pairs)" % (_lab, _m, _n))
        print("    same-sequence p = %.4f, same-ligand p = %.4f" % (_ps, _pl))
        print("    gap between the two means = %.2f programs, p = %.4f"
              % (_gap, _pgap))
    except Exception as e:
        print("  3.6 direct comparison skipped: %s" % e)

    adj = {l: a for l, _, a, _ in holm([(l, p) for l, p, _ in res])}
    with io.open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("key\tvalue\n")
        for label, b, c, pe, obs, lo, hi, pb in SUMMARY:
            k = label.lower().replace(" ", "_").replace(",", "").replace("-", "")
            fh.write("%s_disc\t%d:%d\n" % (k, b, c))
            fh.write("%s_exact\t%.4f\n" % (k, pe))
            fh.write("%s_boot\t%.3f\n" % (k, pb))
            fh.write("%s_lo\t%.1f\n" % (k, lo))
            fh.write("%s_hi\t%.1f\n" % (k, hi))
            fh.write("%s_obs\t%.1f\n" % (k, obs))
            fh.write("%s_holm\t%.3f\n" % (k, adj.get(label, float("nan"))))
        if SEQP[0] is not None:
            fh.write("flips_sequence_p\t%.3f\n" % SEQP[0])
            fh.write("flips_sequence_clusters\t%d\n" % SEQN[0])
            fh.write("flips_sequence_p_adj\t%.3f\n" % SEQP_ADJ[0])
        for nm, n, b, blo, bhi, t, tlo, thi in WILSON:
            k = nm.lower().replace(" ", "_").replace("/", "")
            fh.write("%s_n\t%d\n" % (k, n))
            fh.write("%s_best\t%.1f\n" % (k, b))
            fh.write("%s_best_ci\t%.1f-%.1f\n" % (k, blo, bhi))
            fh.write("%s_top1\t%.1f\n" % (k, t))
            fh.write("%s_top1_ci\t%.1f-%.1f\n" % (k, tlo, thi))
        def _k(nm):
            return nm.lower().replace(" ", "_").replace("/", "")
        for nm, n, t, rk, nv in DECOMP:
            fh.write("%s_dec_top1\t%.1f\n" % (_k(nm), t))
            fh.write("%s_dec_rank\t%.1f\n" % (_k(nm), rk))
            fh.write("%s_dec_never\t%.1f\n" % (_k(nm), nv))
        for nm, ct, cb, ft, fb, st, sb in POPUL:
            fh.write("%s_full_top1\t%.1f\n" % (_k(nm), ft))
            fh.write("%s_full_best\t%.1f\n" % (_k(nm), fb))
            fh.write("%s_sub_top1\t%.1f\n" % (_k(nm), st))
            fh.write("%s_sub_best\t%.1f\n" % (_k(nm), sb))
        for nm, cells in THRESH:
            for cut, t, b in cells:
                fh.write("%s_cut%s_top1\t%.1f\n" % (_k(nm), ("%.1f" % cut).replace(".", ""), t))
                fh.write("%s_cut%s_best\t%.1f\n" % (_k(nm), ("%.1f" % cut).replace(".", ""), b))
        for nm, tlo, thi, blo, bhi, nseq in CLUSTCI:
            fh.write("%s_top1_seqci\t%.1f-%.1f\n" % (_k(nm), tlo, thi))
            fh.write("%s_best_seqci\t%.1f-%.1f\n" % (_k(nm), blo, bhi))
        if GAP:
            fh.write("pair_gap\t%.2f\n" % GAP[0])
            fh.write("pair_gap_p\t%.4f\n" % GAP[1])
            fh.write("pair_seq_p\t%.4f\n" % GAP[2])
            fh.write("pair_lig_p\t%.4f\n" % GAP[3])
        fh.write("common_subset_n\t%d\n" % len(_common))
        fh.write("benchmark_n\t%d\n" % len(_all))
    print()
    print("  wrote %s" % OUT)
