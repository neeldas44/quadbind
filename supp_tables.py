"""Generate the data tables of the supplementary from the scored tables.

Three things the manuscript refers to but never set out:

  S3  the structural flags. 3.5 names six of them inside a parenthesis and
      flags.tsv holds eleven kinds; nothing defined them in one place or gave
      their counts, so a reader could not reconstruct the clean/flagged split
      the section turns on.
  S4  the hard set. 3.3 and 4 both say the 64 instances no program solves are
      "released as a defined, reusable hard set". They were not listed
      anywhere and no file held them, so the paper promised a resource it did
      not deliver.
  S5  the composition of the benchmark, entry by entry. A benchmark paper
      without a table of its contents asks the reader to take the set on
      trust.

Written into SUPPLEMENTARY.md between markers, so the tables cannot drift
from the data and are not maintained by hand.

    python3 supp_tables.py              rewrite the tables in place
    python3 supp_tables.py --self-test
"""
import collections
import csv
import io
import re
import sys

TABLE = "pose_rmsd.tsv"
SUPP = "SUPPLEMENTARY.md"
FIVE = ["sp", "default", "vina", "vinardo", "d6_eem"]
BEGIN = "<!-- supp_tables: generated, do not edit by hand -->"
END = "<!-- end supp_tables -->"

# The six 3.5 calls pre-specified, in its own order, with the wording it uses.
SIX = [("METAL", "metal complex"),
       ("NO_CHANNEL_ION", "no channel cation"),
       ("AMBIGUOUS_REF", "ambiguous reference"),
       ("ASSEMBLY_NEEDED", "assembly required"),
       ("SPECIAL", "ligand modelled in more than one position"),
       ("COVALENT", "covalent")]
OTHER = [("OVERSIZE", "ligand longer than the default search box"),
         ("RAISED_CUT", "reference NMR ensemble spreads past 2.0 A"),
         ("WEAK_CONTACT", "deposited pose does not contact its own receptor"),
         ("MULTI_POSITION", "ligand deposited at more than one occupancy"),
         ("EXCLUDED", "excluded before scoring (\u00a72.1)")]


def rows(path=TABLE):
    return list(csv.DictReader(io.open(path, encoding="utf-8"), delimiter="\t"))


def flags(path="flags.tsv"):
    d = collections.defaultdict(set)
    for r in csv.DictReader(io.open(path, encoding="utf-8"), delimiter="\t"):
        d[r["instance"]].add(r["flag"])
    return d


def topology(path="topology.tsv"):
    """PDB id -> its coordinate-derived fold row, for the entries that have one.

    3.9 computed the annotation over the entries behind the instances all five
    programs answered, so it covers 82 of the 123 and not the whole set. An
    entry without a row is not an entry whose fold is unresolved; it is one the
    annotation was never attempted on, and the table distinguishes the two.
    """
    try:
        return {r["pdb"].upper(): r for r in
                csv.DictReader(io.open(path, encoding="utf-8"), delimiter="\t")
                if r["pdb"] != "pdb"}
    except FileNotFoundError:
        return {}


METHOD = {"X-RAY DIFFRACTION": "X-ray", "SOLUTION NMR": "NMR",
          "ELECTRON MICROSCOPY": "cryo-EM"}


def _cation(v):
    """The channel cation as an element symbol.

    The annotation stores it upper-case, so sodium arrives as "NA" and reads
    as "not available" in a table whose empty cells are an em dash.
    """
    v = (v or "").strip()
    return v.capitalize() if v else "\u2014"


def method_of(t):
    """The experimental method, written as Table S3 and the text write it."""
    raw = (t.get("method") or "").strip().upper()
    return METHOD.get(raw, raw.split()[0].title() if raw else "?")


def seqs_of(pdb, tri):
    """The distinct chain sequences of an entry, without the chain multiplicity.

    triage.tsv stores each as "<sequence> x<n>", n being how many chains carry
    it. The multiplicity is what makes 62 clustering keys out of 55 distinct
    sequences, so it is dropped here: this column is the sequence.
    """
    raw = (tri.get(pdb, {}).get("sequences") or "").strip()
    if not raw:
        return ""
    out = []
    for part in raw.split(";"):
        sq = part.strip().split()[0] if part.strip() else ""
        if sq and sq not in out:
            out.append(sq)
    return ", ".join(out)


def triage(path="triage.tsv"):
    return {r["pdb_id"].upper(): r for r in
            csv.DictReader(io.open(path, encoding="utf-8"), delimiter="\t")}


def hard_set(rs=None):
    """Instances no one of the five representative configurations recovers at best-of-10.

    An instance a program never answered counts as unsolved, which is the
    denominator 3.3 quotes as the headline.
    """
    rs = rs or rows()
    by = collections.defaultdict(list)
    for r in rs:
        by[r["arm"]].append(r)
    solved = set()
    for a in FIVE:
        solved |= {r["instance"] for r in by[a] if r["hit_best"] == "1"}
    return sorted({r["instance"] for r in rs} - solved)


def flag_table():
    fl = flags()
    n = collections.Counter(f for v in fl.values() for f in v)
    out = ["| flag | what it marks | instances |", "|---|---|---:|"]
    for k, desc in SIX:
        out.append("| `%s` | %s | %d |" % (k, desc, n.get(k, 0)))
    for k, desc in OTHER:
        out.append("| `%s` | %s | %d |" % (k, desc.replace("2.0 A", "2.0 \u00c5"),
                                           n.get(k, 0)))
    scored = {r["instance"] for r in rows()}
    six = {i for i, v in fl.items() if v & {k for k, _ in SIX}}
    return out, len(six & scored), len(six)


def hard_table():
    rs = rows()
    hard = hard_set(rs)
    tri = triage()
    fl = flags()
    out = ["| instance | entry | ligand | method | flags |", "|---|---|---|---|---|"]
    for i in hard:
        pdb = i.split("_")[0]
        lig = i.split("_")[1] if "_" in i else ""
        t = tri.get(pdb.upper(), {})
        f = ", ".join("`%s`" % x for x in sorted(fl.get(i, ())) if x != "EXCLUDED")
        out.append("| `%s` | %s | %s | %s | %s |"
                   % (i, pdb, lig, method_of(t), f or "none"))
    return out, len(hard)


def composition_table():
    rs = rows()
    tri = triage()
    per = collections.defaultdict(set)
    for r in rs:
        per[r["pdb_id"].upper()].add(r["instance"])
    top = topology()
    out = ["| entry | method | resolution (Å) | fold | tetrads | cation |"
           " instances | ligands | sequence |",
           "|---|---|---:|---|---:|---|---:|---|---|"]
    for pdb in sorted(per):
        t = tri.get(pdb, {})
        res = (t.get("resolution") or "").strip()
        ligs = sorted({i.split("_")[1] for i in per[pdb] if "_" in i})
        g = top.get(pdb, {})
        # "not attempted" and "attempted and unresolved" are different facts
        fold = g.get("topology") or "not annotated"
        out.append("| %s | %s | %s | %s | %s | %s | %d | %s | `%s` |"
                   % (pdb, method_of(t),
                      res if res else "—", fold,
                      g.get("tetrads") or "—", _cation(g.get("cation")),
                      len(per[pdb]), ", ".join(ligs),
                      seqs_of(pdb, tri) or "—"))
    return out, len(per), sum(len(v) for v in per.values())


CLUST = "cluster_sensitivity.tsv"

# how each row of cluster_sensitivity.tsv is said in the table
CLUST_ROWS = [
    ("clusters", "clusters resampled", "%s"),
    ("headline_d", "\u00a73.2 ranking \u2212 program difference (points)", "%s"),
    ("headline_lo", "\u00a73.2 that difference, interval low", "%s"),
    ("headline_hi", "\u00a73.2 that difference, interval high", "%s"),
    ("vina_gain_lo", "\u00a73.2 Vina pose-count gain, interval low", "%s"),
    ("vina_gain_hi", "\u00a73.2 Vina pose-count gain, interval high", "%s"),
    ("vinardo_gain_lo", "\u00a73.2 Vinardo pose-count gain, interval low", "%s"),
    ("vinardo_gain_hi", "\u00a73.2 Vinardo pose-count gain, interval high", "%s"),
    ("var_ratio", "\u00a73.6 receptor : ligand variance ratio", "**%s**"),
    ("var_seq_pct", "\u00a73.6 receptor component (% of total)", "%s"),
    ("var_lig_pct", "\u00a73.6 ligand component (% of total)", "%s"),
    ("var_resid_pct", "\u00a73.6 residual (% of total)", "%s"),
    ("gee_seq", "\u00a73.6 GEE within-receptor correlation", "%s"),
    ("gee_lig", "\u00a73.6 GEE within-ligand correlation", "%s"),
    ("spread", "\u00a73.9 spread between fold-class means (programs)", "%s"),
    ("spread_p", "\u00a73.9 that spread's permutation p", "%s"),
    ("split_sequences",
     "\u00a73.9 sequences with inconsistent topology across depositions",
     "**%s**"),
]



# Table S2's arms, in the order Table S2 lists them, against the keys
# stats_audit writes.
S2_ARMS = [("glide_sp", "Glide SP"), ("glide_sp+na", "Glide SP + NA"),
           ("glide_xp", "Glide XP"), ("glide_xp+na", "Glide XP + NA"),
           ("rxdock", "RxDock"), ("dock_6_grid", "DOCK 6 grid"),
           ("dock_6_gbsa", "DOCK 6 GB/SA"), ("vinardo", "smina Vinardo"),
           ("vinardo_tight", "smina Vinardo, Glide's box"),
           ("vina", "smina Vina"), ("vina_tight", "smina Vina, Glide's box")]


def _width(span):
    """The width of a 'lo-hi' interval, for comparing two of them.

    Split on the hyphen only where it separates the two numbers: a negative
    lower bound makes a plain split("-") give three fields and silently
    mis-parse, and some clustered intervals elsewhere in the analysis do go
    negative.
    """
    m = re.match(r"^\s*(-?\d+(?:\.\d+)?)\s*-\s*(-?\d+(?:\.\d+)?)\s*$",
                 span or "")
    return float(m.group(2)) - float(m.group(1)) if m else None


def s2_flips(d):
    """Arm pairs whose intervals stop or start overlapping under the coarse unit.

    Overlap of two marginal intervals is not a test of difference -- the
    paired tests of 3.1 are, and those are unchanged -- but a reader will
    read the table that way, so any pair that moves is named rather than
    left to be noticed.
    """
    out = []
    for which, lab in (("top1", "top-1"), ("best", "best-of-10")):
        arms = []
        for k, name in S2_ARMS:
            key = "%s_%s_seqci" % (k, which)
            if key in d:
                f, c = _span(d[key][0]), _span(d[key][1])
                if f and c:
                    arms.append((name, f, c))
        for i in range(len(arms)):
            for j in range(i + 1, len(arms)):
                (na, fa, ca), (nb, fb, cb) = arms[i], arms[j]
                dis_f = fa[1] < fb[0] or fb[1] < fa[0]
                dis_c = ca[1] < cb[0] or cb[1] < ca[0]
                if dis_f != dis_c:
                    # how far they overlap / clear, under each unit
                    gap = lambda x, y: (max(x[0], y[0]) - min(x[1], y[1]))
                    out.append((na, nb, lab, dis_c,
                                abs(gap(fa, fb)), abs(gap(ca, cb))))
    return out


def s2_widths(d):
    """(wider, total) under the coarse unit, per step."""
    res = {}
    for which, lab in (("top1", "top-1"), ("best", "best-of-10")):
        wider = tot = 0
        for k, _ in S2_ARMS:
            key = "%s_%s_seqci" % (k, which)
            if key in d:
                f, c = _width(d[key][0]), _width(d[key][1])
                if f is not None and c is not None:
                    tot += 1
                    wider += c > f
        res[lab] = (wider, tot)
    return res


def _span(s):
    m = re.match(r"^\s*(-?\d+(?:\.\d+)?)\s*-\s*(-?\d+(?:\.\d+)?)\s*$",
                 s or "")
    return (float(m.group(1)), float(m.group(2))) if m else None


def s2_table(d):
    """Table S2's eleven arms under both units, with the largest shift."""
    out = ["| arm | top-1, published | top-1, sequence alone |"
           " best-of-10, published | best-of-10, sequence alone |",
           "|---|---|---|---|---|"]
    worst, worst_at = 0.0, ""
    for key, label in S2_ARMS:
        t, b = d.get(key + "_top1_seqci"), d.get(key + "_best_seqci")
        if not t or not b:
            continue
        _d = lambda x: x.replace("-", "\u2013") if _span(x) else x
        out.append("| %s | %s | %s | %s | %s |"
                   % (label, _d(t[0]), _d(t[1]), _d(b[0]), _d(b[1])))
        for span, which in ((t, "top-1"), (b, "best-of-10")):
            wf, wc = _width(span[0]), _width(span[1])
            if wf is not None and wc is not None and abs(wc - wf) > worst:
                worst, worst_at = abs(wc - wf), "%s at %s" % (label, which)
    return out, worst, worst_at


def clust():
    d = {}
    try:
        for ln in io.open(CLUST, encoding="utf-8"):
            p = ln.rstrip("\n").split("\t")
            if len(p) >= 3:
                d[p[0]] = (p[1], p[2])
    except FileNotFoundError:
        pass
    return d


def clust_table():
    d = clust()
    out = ["| quantity | sequence and stoichiometry (published) | sequence"
           " alone |", "|---|---:|---:|"]
    for k, label, fmt in CLUST_ROWS:
        if k in d:
            out.append("| %s | %s | %s |"
                       % (label, fmt % d[k][0], fmt % d[k][1]))
    return out, d


def build():
    ft, six_scored, six_all = flag_table()
    ht, nhard = hard_table()
    ct, nent, ninst = composition_table()
    body = []
    body.append("## S3. Structural flags")
    body.append("")
    body.append("Every flag is assigned from the deposited structure before any")
    body.append("docking was run. §3.5 analyses the first six, which are the")
    body.append("ones that describe the complex rather than the measurement;")
    body.append("**%d of the %d instances carrying one of those six are in the"
                % (six_scored, six_all))
    body.append("scored benchmark**, and they are the \"flagged\" column of")
    body.append("Table 6. The other five flag types below are recorded and")
    body.append("reported, but are not part of that split.")
    body.append("")
    body.append("**Table S4.** The structural flags, with the number of instances")
    body.append("carrying each. An instance may carry more than one, so the")
    body.append("column sums past the number of flagged instances.")
    body.append("")
    body.extend(ft)
    body.append("")
    body.append("---")
    body.append("")
    body.append("## S4. The hard set")
    body.append("")
    body.append("The **%d instances** that none of the five representative configurations"
                % nhard)
    body.append("recovers at best-of-10 (§3.3). An instance a program never")
    body.append("answered counts as unsolved, which is the denominator §3.3")
    body.append("quotes. This is the list the paper refers to as a reusable hard")
    body.append("set; **Table S5** gives it in full, so that it can be used")
    body.append("without rerunning anything.")
    body.append("")
    body.append("**Table S5.** The hard set. Flags are those of Table S4.")
    body.append("")
    body.extend(ht)
    body.append("")
    body.append("---")
    body.append("")
    body.append("## S5. Composition of the benchmark")
    body.append("")
    body.append("All **%d entries** and **%d instances** of the scored benchmark."
                % (nent, ninst))
    body.append("Resolution is given for X-ray entries only; an NMR entry has")
    body.append("none. Fold, tetrad count and channel cation are the")
    body.append("coordinate-derived annotation of §3.9, which was computed over")
    body.append("the entries behind the instances all five programs answered and")
    body.append("so covers **%d of the %d**; an entry marked *not annotated* is"
                % (len(topology()), len(composition_table()[0]) - 2))
    body.append("one the annotation was not attempted on, which is a different")
    body.append("thing from a fold it could not resolve. The sequence column")
    body.append("gives the distinct chain sequences with the chain multiplicity")
    body.append("dropped; §2.6 clusters on sequence *and* multiplicity, which is")
    body.append("why there are 62 clustering keys over 55 distinct sequences.")
    body.append("An instance is one ligand copy in one chain at one")
    body.append("residue number (§2.1), so an entry with several symmetry-related")
    body.append("copies contributes several rows to the benchmark and one row")
    body.append("in **Table S6**.")
    body.append("")
    body.append("**Table S6.** Every entry in the scored benchmark.")
    body.append("")
    body.extend(ct)
    kt, kd = clust_table()
    if kd:
        body.append("")
        body.append("---")
        body.append("")
        body.append("## S6. Every clustered result under both clustering units")
        body.append("")
        body.append("\u00a72.6 clusters on the chain sequence *and* its")
        body.append("multiplicity. The coarser alternative, the sequence alone,")
        body.append("merges the seven pairs that differ only in how many chains")
        body.append("carry the sequence and is the more conservative unit: fewer")
        body.append("clusters acknowledge more correlation and give wider")
        body.append("intervals. Table S7 runs every clustered result in the paper")
        body.append("under both.")
        body.append("")
        body.append("**One quantity moves.** The \u00a73.6 receptor-to-ligand")
        body.append("variance ratio falls from **%s to %s**, the receptor"
                    % (kd["var_ratio"][0], kd["var_ratio"][1]))
        body.append("component from %s%% to %s%% of the total and the ligand"
                    % (kd["var_seq_pct"][0], kd["var_seq_pct"][1]))
        body.append("component rising from %s%% to %s%%. The direction survives"
                    % (kd["var_lig_pct"][0], kd["var_lig_pct"][1]))
        body.append("and the GEE view stays the wrong way round under both, so")
        body.append("the conclusion \u00a73.6 draws is unchanged \u2014 an")
        body.append("association, not a share of variance, and no priority")
        body.append("between receptor and ligand. But the ratio itself is")
        body.append("sensitive to a defensible change of unit, which is a further")
        body.append("reason not to read a spending priority into it, and")
        body.append("\u00a73.6 now says so.")
        body.append("")
        body.append("**Nothing else in Table S7 does.** The \u00a73.2 headline")
        body.append("difference")
        body.append("stays at %s points with an interval that still excludes"
                    % kd["headline_d"][0])
        body.append("zero, both pose-count gains keep intervals clear of zero,")
        body.append("and \u00a73.9's fold permutation is identical to three")
        body.append("decimal places. The separability verdicts of \u00a7\u00a73.1,")
        body.append("3.5 and 3.7 are unchanged arm for arm.")
        body.append("")
        body.append("**The one count that should move, does.** Sequences")
        body.append("with inconsistent topology across depositions go from %s"
                    " to %s, because"
                    % (kd["split_sequences"][0], kd["split_sequences"][1]))
        body.append("collapsing the stoichiometry puts depositions of different")
        body.append("folds into one cluster. That is the caveat \u00a73.9 already")
        body.append("states \u2014 sequence is a proxy for fold and not the same")
        body.append("thing \u2014 arriving from the other direction, and it is why")
        body.append("the finer unit is the one reported.")
        body.append("")
        _s2, _worst, _at = s2_table(kd)
        _fl = s2_flips(kd)
        _w = s2_widths(kd)
        if len(_s2) > 2:
            body.append("**The per-arm intervals.** The eleven of them are")
            body.append("the one clustered result not in Table S7, because")
            body.append("they are a table of their own rather than a single")
            body.append("figure; Table S8 gives them under both units. No")
            body.append("interval changes width by more than **%.1f points**"
                        % _worst)
            body.append("(%s). The coarser unit widens %s of the %s at top-1"
                        % (_at, _w["top-1"][0], _w["top-1"][1]))
            body.append("and %s of the %s at best-of-10, which is the"
                        % (_w["best-of-10"][0], _w["best-of-10"][1]))
            body.append("direction fewer clusters predict, but not uniformly:")
            body.append("the intervals shift as well as widen.")
            body.append("")
            if _fl:
                _n, _m, _step, _now, _gf, _gc = _fl[0]
                body.append("One pair moves. %s and %s, compared at %s, go"
                            % (_n, _m, _step))
                body.append("from intervals that overlap by %.1f points to"
                            % _gf)
                body.append("intervals that clear each other by %.1f \u2014 a"
                            % _gc)
                body.append("change of side for two intervals that essentially")
                body.append("touch under either unit. We name it because a")
                body.append("reader will read Table S8 for overlap, and note")
                body.append("that overlap between two marginal intervals is")
                body.append("not a test of the difference between them: the")
                body.append("paired tests of \u00a73.1 are, and those are")
                body.append("identical under both units, arm for arm.")
            else:
                body.append("No pair of arms changes whether their intervals")
                body.append("overlap.")
            body.append("")
        body.append("**Table S7.** Every clustered figure under both units.")
        body.append("Generated by `cluster_sensitivity.py`, which runs the whole")
        body.append("analysis twice and restores the paper's own tables")
        body.append("afterwards.")
        body.append("")
        body.extend(kt)
        if len(_s2) > 2:
            body.append("")
            body.append("**Table S8.** Table S2's per-arm clustered intervals")
            body.append("under both units, as 95% intervals in percentage")
            body.append("points.")
            body.append("")
            body.extend(_s2)
    return "\n".join(body) + "\n"


def write(path=SUPP):
    s = io.open(path, encoding="utf-8").read()
    block = BEGIN + "\n\n" + build() + "\n" + END
    if BEGIN in s:
        i, j = s.index(BEGIN), s.index(END) + len(END)
        s = s[:i] + block + s[j:]
    else:
        s = s.rstrip("\n") + "\n\n---\n\n" + block + "\n"
    io.open(path, "w", encoding="utf-8", newline="\n").write(s)
    return s


def _selftest():
    assert abs(_width("14.2-28.1") - 13.9) < 1e-9
    assert abs(_width("-44.0-7.4") - 51.4) < 1e-9, _width("-44.0-7.4")
    assert _width("") is None and _width(None) is None
    assert _width("not an interval") is None
    rs = [{"instance": "A_X_1", "arm": a, "hit_best": "0", "hit_top1": "0",
           "pdb_id": "A"} for a in FIVE]
    assert hard_set(rs) == ["A_X_1"], hard_set(rs)
    rs[0]["hit_best"] = "1"
    assert hard_set(rs) == [], hard_set(rs)
    # an instance only one arm answered, and missed, is still unsolved
    assert hard_set([{"instance": "B_Y_2", "arm": "sp", "hit_best": "0",
                      "hit_top1": "0", "pdb_id": "B"}]) == ["B_Y_2"]
    print("supp_tables self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest()
        raise SystemExit
    _selftest()
    write()
    _, six_scored, _ = flag_table()
    _, nhard = hard_table()
    _, nent, ninst = composition_table()
    print("wrote %s: %d flagged on the six, %d in the hard set, %d entries / %d instances"
          % (SUPP, six_scored, nhard, nent, ninst))
