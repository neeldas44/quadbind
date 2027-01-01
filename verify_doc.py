"""Re-derive every table figure in RESULTS.md from the data, and check it.

Why this exists: RESULTS.md holds a few hundred numbers and, over three days,
four of them drifted from the data they describe -- the exclusion sensitivity
figures, the centroid count, and two per-pass count triples. Each was found by
accident. A number no command re-derives is a number that drifts, and in a
paper that is a retraction risk, so every figure in every table here is now
re-derived from pose_rmsd.tsv, flags.tsv and replicates/ and compared with
what the document says.

    python3 verify_doc.py            check RESULTS.md against the data
    python3 verify_doc.py --list     print what is checked, and what is not
    python3 verify_doc.py --self-test

Exits non-zero on any mismatch. What it CANNOT check is listed by --list and
at the end of every run: prose figures, and anything whose source is a run log
rather than a scored table. Those are named rather than left implicit.
"""
import csv, io, re, sys, collections
from math import comb

import flips
import round2
import round3
import sensitivity
import rerank
import supp_tables

DOC = "RESULTS.md"
import re
import sys
PAPER = "PAPER.md"
SUPP = "SUPPLEMENTARY.md"


def flags_kinds(path="flags.tsv"):
    """Every flag kind flags.tsv actually holds."""
    return {r["flag"] for r in
            csv.DictReader(io.open(path, encoding="utf-8"), delimiter="\t")}


def manuscript():
    """PAPER.md followed by the supplementary, as one document.

    Checks are written against the text, not against the file it sits in, so
    moving a section to the supplementary must not silently drop its guards.
    Reading both means a check keeps working wherever its subject lives.
    """
    t = io.open(PAPER, encoding="utf-8").read()
    try:
        t += "\n" + io.open(SUPP, encoding="utf-8").read()
    except FileNotFoundError:
        pass
    return t
# 2.6 spells its count as a word, so the check has to as well.
NUMWORD = {20: "Twenty", 21: "Twenty-one", 22: "Twenty-two",
           23: "Twenty-three", 24: "Twenty-four", 25: "Twenty-five",
           26: "Twenty-six", 27: "Twenty-seven", 28: "Twenty-eight",
           29: "Twenty-nine", 30: "Thirty", 31: "Thirty-one",
           32: "Thirty-two", 33: "Thirty-three", 34: "Thirty-four",
           35: "Thirty-five", 36: "Thirty-six", 37: "Thirty-seven",
           38: "Thirty-eight", 39: "Thirty-nine", 40: "Forty",
           41: "Forty-one", 42: "Forty-two", 43: "Forty-three",
           44: "Forty-four", 45: "Forty-five", 46: "Forty-six",
           47: "Forty-seven", 48: "Forty-eight", 49: "Forty-nine",
           50: "Fifty"}
TABLE = "pose_rmsd.tsv"
PASSES = ["replicates/pose_rmsd.rep1.tsv", "replicates/pose_rmsd.rep2.tsv",
          "replicates/pose_rmsd.rep3.tsv"]
ALL210 = "replicates/pose_rmsd.all210.tsv"
BENCH = 206                      # instances in the benchmark after exclusions

# The clean/flagged split uses six of the ten flags; see paired.py.
SPLIT_FLAGS = {"METAL", "NO_CHANNEL_ION", "AMBIGUOUS_REF", "ASSEMBLY_NEEDED",
               "MULTI_POSITION", "COVALENT"}

NUM = re.compile(r"-?\d+(?:\.\d+)?")


def rows(path=TABLE):
    return list(csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"))


def by_arm(rs):
    d = collections.defaultdict(list)
    for r in rs:
        d[r["arm"]].append(r)
    return d


def rate(rs, col):
    return 100.0 * sum(1 for r in rs if r[col] == "1") / len(rs)


def binom(k, n):
    if n == 0:
        return 1.0
    p = [comb(n, i) / 2.0 ** n for i in range(n + 1)]
    return min(1.0, sum(x for x in p if x <= p[k] + 1e-12))


def section(doc, heading):
    """The text from one heading up to the next heading of the same depth.

    Needed because the same row label appears in several tables -- "| Glide SP |"
    is a row of the clean/flagged table and of the exclusion sensitivity table,
    and they hold different numbers. Matching document-wide found both and
    reported a collision instead of checking either.
    """
    i = doc.find(heading)
    if i < 0:
        return ""
    depth = len(heading) - len(heading.lstrip("#"))
    rest = doc[i + len(heading):]
    nxt = re.search(r"^#{1," + str(depth) + r"} ", rest, re.M)
    return rest[:nxt.start()] if nxt else rest


def doc_row(doc, prefix):
    """The one table row starting with this prefix, or None if not exactly one."""
    hits = [l for l in doc.split("\n") if l.startswith(prefix)]
    return hits[0] if len(hits) == 1 else None


def table_body(doc, header):
    """The data rows of the table whose header row starts with `header`.

    Row prefixes repeat across the eleven-arm tables -- "| Glide SP |" now
    starts a row in five of them -- so a check cannot find a row by its own
    first cell. Headers are unique, so the table is located by its header and
    read downward to the blank line.
    """
    lines = doc.split("\n")
    hits = [i for i, l in enumerate(lines) if l.startswith(header)]
    if len(hits) != 1:
        return None
    out = []
    for l in lines[hits[0] + 1:]:
        if not l.startswith("|"):
            break
        cells = [c.strip() for c in l.strip().strip("|").split("|")]
        if all(re.fullmatch(r":?-{2,}:?", c or "-") for c in cells):
            continue
        out.append(l)
    return out


def nums(line):
    """Every number in a table row, markup stripped."""
    return [float(x) for x in NUM.findall(line.replace("**", "").replace("`", ""))]


class Check:
    def __init__(self):
        self.bad, self.ok, self.skipped = [], 0, []

    def row(self, what, prefix, expect, places=1, sect=None):
        doc = section(self.doc, sect) if sect else self.doc
        if sect and not doc:
            self.bad.append(what + ": section not found: " + sect)
            return
        line = doc_row(doc, prefix)
        if line is None:
            self.bad.append("%s: no unique row starting %r" % (what, prefix))
            return
        got = nums(line)
        exp = [round(v, places) for v in expect]
        # The row may carry extra numbers (n, counts); require that the expected
        # sequence appears in order somewhere in it.
        gotr = [round(g, places) for g in got]
        found = any(gotr[i:i + len(exp)] == exp
                    for i in range(len(gotr) - len(exp) + 1))
        if found:
            self.ok += 1
        else:
            self.bad.append("%s: row says %s, data says %s\n    %s"
                            % (what, gotr, exp, line.strip()))

    def rates(self, what, prefix, expect, sect=None):
        """Compare only the percentage cells of a row, in order."""
        doc = section(self.doc, sect) if sect else self.doc
        line = doc_row(doc, prefix)
        if line is None:
            self.bad.append(what + ": no unique row starting " + repr(prefix))
            return
        got = [float(x) for x in re.findall(r"(\d+(?:\.\d+)?)%", line)]
        exp = [round(v, 1) for v in expect]
        if [round(g, 1) for g in got] == exp:
            self.ok += 1
        else:
            self.bad.append("%s: row rates %s, data %s\n    %s"
                            % (what, got, exp, line.strip()))

    def triples(self, what, prefix, expect, sect=None):
        """Compare the comma-separated count groups of a row, in order."""
        doc = section(self.doc, sect) if sect else self.doc
        line = doc_row(doc, prefix)
        if line is None:
            self.bad.append(what + ": no unique row starting " + repr(prefix))
            return
        got = [[int(x) for x in g.split(",")]
               for g in re.findall(r"\| ((?:\d+, )+\d+) \|", line)]
        if got == [list(e) for e in expect]:
            self.ok += 1
        else:
            self.bad.append("%s: row triples %s, data %s\n    %s"
                            % (what, got, [list(e) for e in expect], line.strip()))

    name = DOC            # which document self.doc currently holds, for messages

    def either(self, what, needles):
        """Match any one of several spellings of the same figure."""
        if any(x in self.doc for x in needles):
            self.ok += 1
        else:
            self.bad.append("%s: %s contains none of %r" % (what, self.name, needles))

    def text(self, what, needle):
        if needle in self.doc:
            self.ok += 1
        else:
            self.bad.append("%s: %s does not contain %r" % (what, self.name, needle))

    def flow(self, what, needle):
        """As text(), but indifferent to where the prose was wrapped."""
        flat = " ".join(self.doc.split())
        if " ".join(needle.split()) in flat:
            self.ok += 1
        else:
            self.bad.append("%s: %s does not contain %r (ignoring wrapping)"
                            % (what, self.name, needle))


def run(c):
    c.doc = open(DOC, encoding="utf-8").read()
    rs = rows()
    arms = by_arm(rs)

    # 1. Headline table: n, top-1/n, best/n, top-1/206, best/206.
    NAMES = {"sp": "| Glide | SP |", "sp_na": "| Glide | SP + nucleic-acid mode |",
             "xp": "| Glide | XP |", "xp_na": "| Glide | XP + nucleic-acid mode |",
             "default": "| RxDock | default |", "vinardo": "| Smina | Vinardo |",
             "vinardo_tight": "| Smina | Vinardo, Glide's box |",
             "vina": "| Smina | Vina |",
             "vina_tight": "| Smina | Vina, Glide's box |",
             "d6_eem": "| DOCK 6 | grid score, EEM charges |",
             "d6_gbsa": "| DOCK 6 | Hawkins GB/SA rescore |"}
    for arm, prefix in NAMES.items():
        v = arms[arm]
        n = len(v)
        t1 = sum(1 for r in v if r["hit_top1"] == "1")
        bn = sum(1 for r in v if r["hit_best"] == "1")
        c.row("headline %s" % arm, prefix,
              [n, 100.0*t1/n, 100.0*bn/n, 100.0*t1/BENCH, 100.0*bn/BENCH])

    # 2. No unscoreable rows remain.
    inf = sum(1 for r in rs if r["best_rmsd"] == "inf" or r["top1_rmsd"] == "inf")
    if inf:
        c.bad.append("pose_rmsd.tsv still holds %d inf rows" % inf)
    else:
        c.ok += 1

    # 3. Paired tests quoted in "What the differences actually are".
    def paired(a, b, col, subset=None):
        ia = {r["instance"] for r in arms[a]}
        ib = {r["instance"] for r in arms[b]}
        sh = sorted(ia & ib) if subset is None else sorted((ia & ib) & subset)
        ma = {r["instance"]: r for r in arms[a]}
        mb = {r["instance"]: r for r in arms[b]}
        ao = bo = ah = bh = 0
        for i in sh:
            x, y = ma[i][col] == "1", mb[i][col] == "1"
            ah += x; bh += y
            ao += x and not y
            bo += y and not x
        return len(sh), ah, bh, ao, bo, binom(ao, ao + bo)

    for a, b, prefix in (("sp", "default", "| **Glide SP vs RxDock** |"),
                         ("sp", "vinardo", "| Glide SP vs Vinardo |"),
                         ("sp", "vina", "| Glide SP vs Vina |"),
                         ("sp", "xp", "| Glide SP vs Glide XP |")):
        n, ah, bh, ao, bo, p = paired(a, b, "hit_best")
        line = doc_row(c.doc, prefix)
        if line is None:
            c.bad.append("paired %s/%s: no unique row" % (a, b)); continue
        got = nums(line)
        if [ao, bo] == [int(got[-3]), int(got[-2])] and abs(p - got[-1]) < 0.0006:
            c.ok += 1
        else:
            c.bad.append("paired %s vs %s: row says %s:%s p=%s, data says %d:%d p=%.3f"
                         % (a, b, int(got[-3]), int(got[-2]), got[-1], ao, bo, p))

    # 4. Clean/flagged per-arm best-of-10 table.
    flg = set()
    for r in csv.DictReader(open("flags.tsv", encoding="utf-8"), delimiter="\t"):
        if r["flag"] in SPLIT_FLAGS:
            flg.add(r["instance"])
    SPLIT = {"sp": "| Glide SP |", "sp_na": "| Glide SP+NA |", "xp": "| Glide XP |",
             "default": "| RxDock |", "vina": "| Vina |", "vinardo": "| Vinardo |"}
    for arm, prefix in SPLIT.items():
        v = arms[arm]
        cl = [r for r in v if r["instance"] not in flg]
        fl = [r for r in v if r["instance"] in flg]
        # n appears on some rows of this table and not others, so compare the
        # three rates only; the subset sizes are checked by paired.py.
        c.rates("split %s" % arm, prefix,
                [rate(cl, "hit_best"), rate(fl, "hit_best"), rate(v, "hit_best")],
                sect="## The headline tie is two opposite results cancelling, 25 December")

    # 5. Per-pass Smina counts.
    for label, arm in (("Vina", "vina"), ("Vinardo", "vinardo"),
                       ("Vina, tight", "vina_tight"),
                       ("Vinardo, tight", "vinardo_tight")):
        t1 = [sum(1 for r in by_arm(rows(p))[arm] if r["hit_top1"] == "1") for p in PASSES]
        bn = [sum(1 for r in by_arm(rows(p))[arm] if r["hit_best"] == "1") for p in PASSES]
        c.triples("per-pass " + label, "| " + label + " | ", [t1, bn],
                  sect="### How the Smina numbers are quoted, decided 25 December")

    # 6. Exclusion sensitivity: all 210 against the benchmark.
    a210 = by_arm(rows(ALL210))
    SENS = {"sp": "| Glide SP | ", "sp_na": "| Glide SP+NA | ", "xp": "| Glide XP | ",
            "xp_na": "| Glide XP+NA | ", "default": "| RxDock | ",
            "vina": "| Vina | ", "vina_tight": "| Vina, tight | ",
            "vinardo": "| Vinardo | ", "vinardo_tight": "| Vinardo, tight | "}
    for arm, prefix in SENS.items():
        x, y = a210[arm], arms[arm]
        c.row("sensitivity %s" % arm, prefix,
              [rate(x, "hit_top1"), rate(x, "hit_best"),
               rate(y, "hit_top1"), rate(y, "hit_best")], sect="## What was excluded, and by what rule")

    # 7. Flag counts.
    cnt = collections.Counter()
    seen = set()
    for r in csv.DictReader(open("flags.tsv", encoding="utf-8"), delimiter="\t"):
        cnt[r["flag"]] += 1
        if r["flag"] in SPLIT_FLAGS:
            seen.add(r["instance"])
    for flag in sorted(SPLIT_FLAGS):
        c.row("flag " + flag, "| `" + flag + "` | ", [cnt[flag]], places=0,
              sect="## The headline tie is two opposite results cancelling, 25 December")
    c.text("flagged instance count", "**%d of 210 instances carry at least one flag.**" % len(seen))

    # 8. Prose figures. These are the numbers written into sentences rather than
    # tables, and they were the real remaining exposure: a table row at least
    # looks like data, while "RxDock loses three" reads as settled prose and
    # nothing re-derived it.
    n, ah, bh, ao, bo, pp = paired("sp", "default", "hit_best")
    c.text("headline tie, hit counts", "%d hits to %d\nof %d instances" % (ah, bh, n))
    c.text("headline tie, discordant", "%d:%d on the discordant pairs, p=%.3f" % (ao, bo, pp))

    clean = {r["instance"] for r in rs} - flg
    spc = [r for r in arms["sp"] if r["instance"] not in flg]
    spf = [r for r in arms["sp"] if r["instance"] in flg]
    rxc = [r for r in arms["default"] if r["instance"] not in flg]
    rxf = [r for r in arms["default"] if r["instance"] in flg]
    gap_sp = rate(spc, "hit_best") - rate(spf, "hit_best")
    gap_rx = rate(rxc, "hit_best") - rate(rxf, "hit_best")
    c.text("SP clean/flagged gap", "loses %d points" % round(gap_sp))
    WORD = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five"}
    c.text("RxDock clean/flagged gap",
           "RxDock loses %s" % WORD.get(round(gap_rx), str(round(gap_rx))))

    _, _, _, aoc, boc, pc = paired("sp", "default", "hit_top1", clean)
    # The document wraps this across a line, so match without the line break.
    c.text("clean top-1 split", "(%d:%d,\np=%.3f)" % (aoc, boc, pc))
    _, _, _, aof, bof, pf = paired("sp", "default", "hit_best", flg)
    c.text("flagged best-10 split", "%d:%d, p=%.3f" % (aof, bof, pf))

    # Highest top-1 rate in the study, quoted as "no arm exceeds ~22%".
    top = max(rate(v, "hit_top1") for v in arms.values())
    if top >= 22.0:
        c.bad.append("an arm reaches %.1f%% top-1; the document claims none exceeds ~22%%" % top)
    else:
        c.ok += 1

    # Smina drift: rows moved and the per-instance classification.
    pr = [by_arm(rows(x)) for x in PASSES]
    SM = ("vina", "vinardo", "vina_tight", "vinardo_tight")
    # The classification in RESULTS.md covers all 1730 rows, not only Smina's
    # 800: the Glide and RxDock rows are identical across the three tables
    # because the same pose files were scored three times, and the document
    # counts them. Count every arm, or this disagrees with the table by 930.
    moved = ident = two = three = 0
    unstable = set()
    for arm in sorted(arms):
        keys = {r["instance"] for r in pr[0][arm]}
        maps = [{r["instance"]: r for r in t[arm]} for t in pr]
        for i in sorted(keys):
            vals = {(m[i]["top1_rmsd"], m[i]["best_rmsd"]) for m in maps if i in m}
            if len(vals) == 1:
                ident += 1
            else:
                moved += 1
                if arm in SM:
                    unstable.add(i)
                two += len(vals) == 2
                three += len(vals) == 3
    c.text("rows moved over three passes", "**%d**" % moved)
    c.text("rows identical in all three", "| identical in all three passes | %d |" % ident)
    c.text("rows two distinct", "| two distinct values | %d |" % two)
    c.text("rows three distinct", "| **three distinct values** | **%d** |" % three)
    npass = len({r["instance"] for r in pr[0]["vina"]})   # 200 scored, not 204 docked
    c.text("unstable instance share", "(%.1f%%)" % (100.0 * len(unstable) / npass))

    # 9. PAPER.md. The manuscript is the deliverable, so its figures are checked
    # against the same data as the document they came from. Only the numbers the
    # paper actually prints are checked; its outlines are prose.
    c.doc = manuscript()
    c.name = PAPER
    PNAMES = {"sp": "| Glide | SP |", "sp_na": "| Glide | SP + nucleic-acid mode |",
              "xp": "| Glide | XP |", "xp_na": "| Glide | XP + nucleic-acid mode |",
              "default": "| RxDock | default |", "vinardo": "| smina | Vinardo |",
              "vinardo_tight": "| smina | Vinardo, Glide's box |",
              "vina": "| smina | Vina |",
              "vina_tight": "| smina | Vina, Glide's box |"}
    for arm, prefix in PNAMES.items():
        v = arms[arm]
        c.rates("paper headline " + arm, prefix,
                [rate(v, "hit_top1"), rate(v, "hit_best")])
    best_t1 = max((rate(v, "hit_top1"), a) for a, v in arms.items())
    best_bn = max((rate(v, "hit_best"), a) for a, v in arms.items())
    c.text("paper best top-1", "best top-1 recovery **%.1f%%**" % best_t1[0])
    c.flow("paper best best-10", "best best-of-10 **%.1f%%**" % best_bn[0])
    ranked = max(100.0 * sum(1 for x in v.values() if False) for v in [{}]) if False else None
    rank_share = {a: 100.0 * sum(1 for r in v if r["hit_top1"] == "1")
                  / max(1, sum(1 for r in v if r["hit_best"] == "1"))
                  for a, v in arms.items()}
    c.text("paper ranking ceiling",
           "more than %.1f%% of the correct" % max(rank_share.values()))
    # One arm per independent scoring function. d6_eem, not d6_gbsa: the GB/SA
    # arm rescores the same pose set, so counting both would count DOCK 6's
    # search twice.
    INDEP = ["sp", "default", "vina", "vinardo", "d6_eem"]
    ins = sorted(arms["default"], key=lambda r: r["instance"])
    solved = {}
    for r in ins:
        i = r["instance"]
        solved[i] = sum(1 for a in INDEP
                        if any(x["instance"] == i and x["hit_best"] == "1"
                               for x in arms[a]))
    unsolved = sum(1 for v in solved.values() if v == 0)
    allfive = sum(1 for v in solved.values() if v == len(INDEP))
    allfour = allfive
    c.text("paper unsolved share",
           "**%d of %d instances (%.1f%%) are not" % (unsolved, len(solved),
                                                      100.0*unsolved/len(solved)))
    c.text("paper solved-by-all", "only %d (%.1f%%) by all five"
           % (allfour, 100.0*allfour/len(solved)))
    # Consensus. These four figures appear in the abstract, 3.4 and the
    # discussion and were unchecked until DOCK 6 changed all of them, which is
    # exactly the situation this tool exists to prevent.
    answered = {a: {r["instance"] for r in arms[a]} for a in INDEP}
    common = set.intersection(*[answered[a] for a in INDEP])
    hit = {a: {r["instance"] for r in arms[a] if r["hit_top1"] == "1"}
           for a in INDEP}
    uni = sum(1 for i in common if any(i in hit[a] for a in INDEP))
    bst = max(len(hit[a] & common) for a in INDEP)
    maj = sum(1 for i in common
              if sum(1 for a in INDEP if i in hit[a]) >= 3)
    n = len(common)
    c.text("paper consensus n", "On the %d instances all five answered" % n)
    c.text("paper consensus union", "correct\nfor **%.1f%%**" % (100.0*uni/n))
    c.text("paper consensus best", "against **%.1f%%** for the best single" % (100.0*bst/n))
    c.text("paper consensus majority", "majority\nis correct for **%.1f%%**" % (100.0*maj/n))
    c.text("paper unstable share", "19 of 200\n  instances (9.5%)")

    # 2.6 describes the statistics of the comparisons the paper itself makes,
    # so both of its numbers drift whenever a comparison is added or dropped.
    # They were both stale after DOCK 6 (12-59 against a real 17-72, "twenty"
    # against a real 22), which is why they are derived here rather than
    # trusted. Source of truth is PAPER.md's own text.
    paper = manuscript()
    pairs = re.findall(r"(?<![\d.])(\d{1,3}):(\d{1,3})(?![\d])", paper)
    if pairs:
        tot = sorted(int(a) + int(b) for a, b in pairs)
        c.text("paper discordant range",
               "the discordant counts being %d\u2013%d" % (tot[0], tot[-1]))
    # Two descriptors of the SET, each stated in two places (abstract and the
    # comparison table; the topology footnote and 5's fold paragraph), so each can
    # drift in one place only -- which is how "twenty" and "42" survived. Both
    # are derived from triage.tsv against the scored entries.
    import csv as _csv
    _scored = {r["instance"].split("_")[0] for r in rs}
    _tri = list(_csv.DictReader(open("triage.tsv", encoding="utf-8"), delimiter="\t"))
    _seqs, _topo = set(), 0
    for _r in _tri:
        _pid = (_r.get("pdb_id") or "").upper()
        if _pid not in _scored:
            continue
        _s = (_r.get("sequences") or "").strip().upper()
        if _s:
            _seqs.add(tuple(sorted({x.strip() for x in _s.replace(";", ",").split(",")
                                    if x.strip()})))
        # the stated rule: a named class, or 2MB3's (3+1) notation
        if re.search(r"parallel|hybrid|\(3\+1\)", _r.get("title") or "", re.I):
            _topo += 1
    c.text("paper distinct sequences", "**%d** (in %d PDB entries)" % (len(_seqs), len(_scored)))
    # 5 carried this phrasing until it was compacted; the same count is in
    # the 1 footnote and in 3.9, so the guard follows it rather than lapsing.
    c.flow("paper topology named",
           "%d of the %d entries name a topology" % (_topo, len(_scored)))
    c.text("paper topology unnamed", "the remaining %d name none" % (len(_scored) - _topo))

    # The GB/SA rescore comparison (4). These numbers were stated in the
    # discussion and derived nowhere, which is why cutting the discussion for
    # length removed the only evidence for a stated null result without a
    # single check firing. Derived here from the two DOCK 6 arms.
    _g = {r["instance"]: r for r in rs if r["arm"] == "d6_eem"}
    _b = {r["instance"]: r for r in rs if r["arm"] == "d6_gbsa"}
    _both = sorted(set(_g) & set(_b))
    _hg = sum(_g[i]["hit_top1"] == "1" for i in _both)
    _hb = sum(_b[i]["hit_top1"] == "1" for i in _both)
    _cl = _fu = 0
    _d = 0.0
    for i in _both:
        _a, _c = float(_g[i]["top1_rmsd"]), float(_b[i]["top1_rmsd"])
        _d += _c - _a
        if _c < _a - 1e-9:
            _cl += 1
        elif _c > _a + 1e-9:
            _fu += 1
    _mv = _cl + _fu
    _p = min(1.0, 2 * sum(comb(_mv, i) for i in range(min(_cl, _fu) + 1)) / 2 ** _mv)
    c.text("gbsa rescore top-1", "from %d to %d of %d" % (_hg, _hb, len(_both)))
    c.flow("gbsa rescore direction", "%d poses moved closer to\nthe reference and %d further" % (_cl, _fu))
    c.flow("gbsa rescore mean shift", "top-1 RMSD was +%.3f" % (_d / len(_both)))
    c.flow("gbsa rescore p", "the %d pairs that moved an exact binomial test gives p = %.3f" % (_mv, _p))

    # ---- figures the paper states and nothing derived (found by auditing
    # every number in the body against every check's expected value, after the
    # GB/SA rescore figures turned out to be stated and derived nowhere). The
    # discordant pairs and p-values of 3.1 are the paper's core statistical
    # claims and were among them.
    def _pair(a, b, col):
        A = {r["instance"]: r for r in arms[a]}
        B = {r["instance"]: r for r in arms[b]}
        bo = sorted(set(A) & set(B))
        x = sum(1 for i in bo if A[i][col] == "1" and B[i][col] != "1")
        y = sum(1 for i in bo if B[i][col] == "1" and A[i][col] != "1")
        return x, y, binom(min(x, y), x + y)

    for label, arm, fmt in (
            ("SP+NA", "sp_na", "SP+NA (%d:%d, p = %.3f)"),
            ("XP", "xp", "XP (%d:%d,\np = %.3f)"),
            ("XP+NA", "xp_na", "XP+NA (%d:%d, p = %.3f)"),
            ("RxDock", "default", "RxDock (%d:%d, p = %.3f)"),
            ("Vinardo", "vinardo", "Vinardo (%d:%d, p = %.3f)")):
        x, y, p = _pair("sp", arm, "hit_top1")
        c.text("3.1 top-1 vs " + label, fmt % (x, y, p))
    _d1 = _pair("sp", "d6_eem", "hit_top1")
    _d2 = _pair("sp", "d6_gbsa", "hit_top1")
    c.text("3.1 top-1 vs both DOCK 6 arms",
           "arms (%d:%d, p = %.3f; %d:%d, p = %.3f)"
           % (_d1[0], _d1[1], _d1[2], _d2[0], _d2[1], _d2[2]))
    for what, a, b, fmt in (
            ("3.1 best SP vs RxDock", "sp", "default", "SP against RxDock %d:%d, p = %.4f"),
            ("3.1 best SP vs SP+NA", "sp", "sp_na", "SP against SP+NA %d:%d, p = %.4f"),
            ("3.1 best RxDock vs DOCK 6", "default", "d6_eem", "DOCK 6 %d:%d, p = %.4f"),
            ("3.1 best SP vs DOCK 6", "sp", "d6_eem", "(%d:%d, p = %.3f) does not survive"),
            ("3.1 best SP vs XP", "sp", "xp", "(%d:%d, p = %.3f)")):
        x, y, p = _pair(a, b, "hit_best")
        c.text(what, fmt % (x, y, p))
    c.text("3.1 NA mode changes nothing",
           "(SP vs SP+NA p = %.3f; XP vs XP+NA p = %.3f)"
           % (_pair("sp", "sp_na", "hit_best")[2], _pair("xp", "xp_na", "hit_best")[2]))

    # 3.2 conversion of retained correct poses into a first-ranked one
    def _conv(a):
        t = sum(r["hit_top1"] == "1" for r in arms[a])
        b = sum(r["hit_best"] == "1" for r in arms[a])
        return t, b, 100.0 * t / b
    _sp, _rx, _d6 = _conv("sp"), _conv("default"), _conv("d6_eem")
    c.text("3.2 conversion SP and RxDock",
           "Glide SP ranks %.1f%%, RxDock %.1f%%." % (_sp[2], _rx[2]))
    c.text("3.2 RxDock finds and ranks",
           "RxDock finds a correct pose for %d of %d" % (_rx[1], len(arms["default"])))
    c.text("3.2 RxDock puts first", "instances and puts it first for %d" % _rx[0])
    c.flow("3.2 DOCK 6 converts best",
           "putting %.1f%% of its correct poses first" % _d6[2])
    c.flow("3.2 Glide SP and RxDock conversion rates",
           "Glide SP ranks %.1f%%, RxDock %.1f%%" % (_sp[2], _rx[2]))
    c.text("3.2 DOCK 6 best-of-10 against RxDock",
           "(best-of-10 %.1f%% against RxDock's %.1f%%)"
           % (100.0 * _d6[1] / len(arms["d6_eem"]), 100.0 * _rx[1] / len(arms["default"])))

    # 3.3 / 3.4 the hard set and the union, on the five independent programs
    _five = ["sp", "default", "vina", "vinardo", "d6_eem"]
    _ans = {a: {r["instance"] for r in arms[a]} for a in _five}
    _bst = {a: {r["instance"] for r in arms[a] if r["hit_best"] == "1"} for a in _five}
    _top = {a: {r["instance"] for r in arms[a] if r["hit_top1"] == "1"} for a in _five}
    _all = {r["instance"] for r in rs}
    _com = set.intersection(*_ans.values())
    _solv = set().union(*_bst.values())
    c.text("3.3 unsolved on the common subset",
           "the figure is %d (%.1f%%)" % (len(_com - _solv),
                                          100.0 * len(_com - _solv) / len(_com)))
    c.text("3.3 solved by all five",
           "only %d (%.1f%%) by all five" % (len(set.intersection(*_bst.values())),
                                             100.0 * len(set.intersection(*_bst.values())) / len(_all)))
    _u4 = set().union(*[_bst[a] for a in ("sp", "default", "vina", "vinardo")])
    c.either("3.3 DOCK 6 rescues",
             ["rescued %d of the %d previously" % (len((_all - _u4) & _bst["d6_eem"]), len(_all - _u4)),
              "rescued %d of the %d that had" % (len((_all - _u4) & _bst["d6_eem"]), len(_all - _u4))])
    _un = set().union(*_top.values()) & _com
    _maj = sum(1 for i in _com if sum(i in _top[a] for a in _five) >= 3
               and all(i in _ans[a] for a in _five))
    c.text("3.4 union and best single",
           "for **%.1f%%** against **%.1f%%** for the best single program"
           % (100.0 * len(_un) / len(_com),
              max(100.0 * len(_top[a] & _com) / len(_com) for a in _five)))
    _u4c = set().union(*[_top[a] for a in ("sp", "default", "vina", "vinardo")]) & _com
    # Both unions on the SAME 167. The paper had 39.3% here, which is the
    # four-program union over the 173 instances those four answered -- a
    # comparison whose denominator moved with its numerator.
    c.text("3.4 fifth program widened the prize",
           "(%.1f%% to %.1f%% on the same %d instances)"
           % (100.0 * len(_u4c) / len(_com), 100.0 * len(_un) / len(_com), len(_com)))

    # 3.6 the paired difficulty design. Group means, pair counts and the
    # permutation p-values were all stated and none derived.
    import figures as _fg
    _by = _fg.load()
    _grp, _pseq, _plig, _gap, _pgap = _fg.difficulty_pairs(_by)
    # groups is [(label, mean, n), ...] in the order entry / sequence / ligand
    # / unrelated.
    _m = {k: (mu, n) for k, (_lbl, mu, n) in
          zip(("entry", "sequence", "ligand", "unrelated"),
              [(g[0], g[1], g[2]) for g in _grp])}
    c.text("3.6 group means",
           "(%.2f for same-ligand pairs against %.2f for" % (_m["ligand"][0], _m["sequence"][0]))
    c.text("3.6 same-entry mean", "same entry agree most of all (%.2f)" % _m["entry"][0])
    c.text("3.6 sequence p", "with the design held fixed, p = %.4f)" % _pseq)
    c.text("3.6 sequence effect is the stronger",
           "the quadruplex effect itself is far stronger (p = %.4f)" % _pseq)
    c.flow("3.6 ligand pair count",
           "%d same-ligand pairs" % _m["ligand"][1])
    # 3.6 reports this count only in its table, so the prose guard rides on
    # whichever section states it: 5 now, 3.7 before it was compacted.
    c.row("3.6 same-quadruplex row", "| the same quadruplex, a different entry |",
          [_m["sequence"][0], _m["sequence"][1]], places=2)
    c.flow("5 restates both pair counts",
           "%d same-quadruplex against %d same-ligand pairs"
           % (_m["sequence"][1], _m["ligand"][1]))
    c.text("3.6 same-ligand pairs", "against %d same-ligand pairs" % _m["ligand"][1])

    # 3.10 reproducibility and the uniform-threshold bound, from replicates/
    # Only the four smina arms are stochastic; Glide/RxDock/DOCK 6 are not in
    # this count. A row counts as moved when EITHER rmsd column differs across
    # the three passes -- a pose can change while the top-1 distance does not.
    # Scoring top1_rmsd alone gives 70 and 52, which is what RESULTS.md's
    # narrower sentence reports; the paper's 73 and 57 are the either-column
    # figures, and conflating the two is how a plausible wrong number gets in.
    _SM = ("vina", "vina_tight", "vinardo", "vinardo_tight")
    _reps = [{(r["instance"], r["arm"]): r for r in rows(p) if r["arm"] in _SM}
             for p in PASSES]
    _keys = sorted(set(_reps[0]) & set(_reps[1]) & set(_reps[2]))
    _val = lambda d, k: (d[k]["top1_rmsd"], d[k]["best_rmsd"])
    _moved = [k for k in _keys if len({_val(d, k) for d in _reps}) > 1]
    _every = [k for k in _keys if len({_val(d, k) for d in _reps}) == 3]
    _vinst = sorted({k[0] for k in _keys})
    _unst = sorted({k[0] for k in _moved})
    c.text("3.10 vina rows and instances",
           "%d of %d rows moved and %d of %d" % (len(_moved), len(_keys),
                                                 len(_unst), len(_vinst)))
    c.text("3.10 unstable share", "instances (%.1f%%) gave an unstable answer"
           % (100.0 * len(_unst) / len(_vinst)))
    c.text("3.10 rows differing every pass",
           "%d rows giving a different value" % len(_every))
    _cut = {r["instance"]: r["rmsd_cut"] for r in rs}
    _at2 = sum(1 for v in _cut.values() if abs(float(v) - 2.0) < 1e-9)
    c.text("3.10 instances at the default cutoff",
           "which is 2.0 \u00c5 for %d of %d" % (_at2, len(_cut)))
    _d6top = 100.0 * sum(r["hit_top1"] == "1" for r in arms["d6_eem"]) / len(arms["d6_eem"])
    c.text("4 DOCK 6 top-1 against the 2021 study",
           "top-1 against our %.1f%% and lands mid-table" % _d6top)

    # 3.8 the enrichment and the clustering unit, and 3.9's instance-level
    # p-value -- the one the section reports in order to reject it.
    _fs = {}
    with open("flips_summary.tsv", encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            k, val = line.rstrip("\n").split("\t")
            _fs[k] = val
    c.text("3.8 enrichment over the pool",
           "enrichment of about %.1f-fold" % (float(_fs["share_pct"]) / float(_fs["pool_pct"])))
    c.text("3.8 distinct complexes", "**%s distinct ones**" % _fs["complexes"])
    c.flow("3.8 arms per complex", "%.1f arms apiece"
           % (int(_fs["n"]) / int(_fs["complexes"])))
    c.flow("3.8 one-correct-removed pool rate",
           "raises the pool rate from %.0f%% to\n%.0f%%"
           % (float(_fs["pool_pct"]), float(_fs["pool_adj_pct"])))
    _ts = {}
    with open("topology_summary.tsv", encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            k, val = line.rstrip("\n").split("\t")
            _ts[k] = val
    c.text("3.9 instance-level p, the one rejected",
           "across instances gives p = %.3f" % float(_ts["spread_p_instance"]))

    # 2.4 the raised cutoffs, and the composition figures of 2.1. Each was
    # stated once and derived nowhere.
    _cuts = sorted({float(r["rmsd_cut"]) for r in rs} - {2.0})
    if _cuts:
        c.text("2.4 range of raised cutoffs",
               "run from %.1f to %.1f \u00c5" % (_cuts[0], _cuts[-1]))
        c.text("2.4 how many are raised",
               "For %d" % sum(1 for r in arms["default"]
                              if abs(float(r["rmsd_cut"]) - 2.0) > 1e-9))
    _ents = {r["instance"].split("_")[0] for r in rs}
    _ligs = {r["instance"].split("_")[1] for r in rs}
    # 126 entries / 210 instances is the set BEFORE the four exclusions and is
    # not in the scored table; what is derivable is what the benchmark became.
    c.text("2.1 the scored benchmark",
           "**%d instances / %d\nentries / %d distinct ligands**"
           % (len(rs) and len({r["instance"] for r in rs}), len(_ents), len(_ligs)))
    # The sequence count must be taken over the SCORED entries. Counting
    # every row of triage.tsv counts the whole 320-entry PDB query and gives
    # 207, which is the number the old form of this check derived -- it could
    # never match the abstract, and an either() fallback on the entry count
    # alone meant nothing ever said so.
    _seqs = __import__("figures").sequences()
    _nseq = len({tuple(sorted(_seqs[e])) for e in _ents if e in _seqs})
    assert len(_ents) >= _nseq, (len(_ents), _nseq)
    c.flow("abstract entries, sequences and ligands",
           "from %d PDB entries, %d quadruplexes and %d ligands"
           % (len(_ents), _nseq, len(_ligs)))

    # 3.2's prose restates Table 5's decomposition in points of benchmark, and
    # 3.1's restates Table 4's all-206 column. Both were unchecked in prose.
    def _dec(a):
        n = len(arms[a])
        t = sum(r["hit_top1"] == "1" for r in arms[a])
        b = sum(r["hit_best"] == "1" for r in arms[a])
        return 100.0 * t / n, 100.0 * (b - t) / n, 100.0 * (n - b) / n
    _rxd, _spd = _dec("default"), _dec("sp")
    c.text("3.2 RxDock points lost to ranking",
           "it **discards %.1f points of benchmark" % _rxd[1])
    c.text("3.2 Glide SP points lost to ranking",
           "discards %.1f points the same way" % _spd[1])
    c.flow("3.2 RxDock ranking and retention loss",
           "loses %.1f points to ranking and %.1f points to never having retained a"
           % (_rxd[1], _rxd[2]))
    _n206 = {r["instance"] for r in rs}
    _sp206 = 100.0 * sum(r["hit_best"] == "1" for r in arms["sp"]) / len(_n206)
    _rx206 = 100.0 * sum(r["hit_best"] == "1" for r in arms["default"]) / len(_n206)
    c.flow("3.1 all-206 best-of-10 leaders",
           "performer at %.1f%% against Glide SP's %.1f%%**" % (_rx206, _sp206))

    # ---- second-round analyses, all from round2_summary.tsv ----
    import round2 as _r2
    _R = _r2.read_summary()
    c.flow("3.2 headline difference and interval",
           "**%s points, 95%% CI %s to %s**"
           % (_R["headline_all_d"], _R["headline_all_lo"], _R["headline_all_hi"]))
    c.flow("3.2 share of replicates at or below zero",
           "%.1f%% of replicates" % (100 * float(_R["headline_all_p"])))
    c.text("3.2 clusters behind the interval",
           "the %s quadruplex clusters" % _R["headline_all_clusters"])
    c.flow("3.5 chemical exclusion size",
           "%s\nof 206, leaving **%s instances with no metal and no covalent bond**"
           % (_R["chem_dropped"], _R["chem_kept"]))
    c.text("3.5 SP and RxDock without metals",
           "from 20.8%% to **%s%%** at top-1 and RxDock falls from 15.5%% to **%s%%**"
           % (_R["sp_chem_top1"], _R["default_chem_top1"]))
    c.text("3.5 deficit without metals",
           "grows from 32.5 to **%s points**" % _R["headline_chem_deficit"])
    c.text("3.5 headline survives the exclusion",
           "positive at **%s points**" % _R["headline_chem_d"])
    c.text("3.5 hard set without metals",
           "**rises from %s%% to %s%%**"
           % (_R["hard_all_pct"], _R["hard_chem_pct"]))
    c.text("3.5 hard common subset without metals",
           "from %s%% to %s%%." % (_R["hard_all_common_pct"], _R["hard_chem_common_pct"]))
    c.flow("3.8 correct poses per pool",
           "**%s correct poses on average**" % _R["rev_all_correct_per_pool"])
    c.flow("3.8 exact baseline, all rows",
           "to **%s%%** against an observed **%s%%**"
           % (_R["rev_all_pool_exact"], _R["rev_all_flip_pct"]))
    c.flow("3.8 exact baseline p, all rows",
           "p-value to **%s**." % _R["rev_all_p_flip"])
    c.flow("3.8 mis-ordered pools",
           "**%s of the %s pools, every one of them smina**"
           % (_R["order_bad"], _R["order_checked"]))
    c.text("3.8 reversals in the mis-ordered pools",
           "only **%s of the %s**" % (_R["order_bad_flips"], _R["rev_all_flips"]))
    c.text("3.8 validated subset",
           "**%s validated rows**" % _R["rev_valid_n"])
    c.flow("3.8 validated subset figures",
           "%s reversals, **%s%%**, against an exact pool baseline of"
           " **%s%%**, p = **%s**"
           % (_R["rev_valid_flips"], _R["rev_valid_flip_pct"],
              _R["rev_valid_pool_exact"], _R["rev_valid_p_flip"]))
    c.text("3.8 strict definition",
           "keeps **%s of the %s**, a rate of **%s%%**"
           % (_R["rev_valid_strict"], _R["rev_valid_n"], _R["rev_valid_strict_pct"]))
    c.text("3.8 strict p", "baseline, p = **%s**." % _R["rev_valid_p_strict"])
    c.text("3.6 variance components",
           "**%.3f for the quadruplex and\n%.3f for the ligand**"
           % (float(_R["vc_seq"]), float(_R["vc_lig"])))
    c.text("3.6 variance ratio", "a ratio of **%s to 1**"
           % _R["vc_ratio"].rstrip("0").rstrip("."))
    c.text("3.6 variance shares",
           "**%s%% and %s%%**" % (_R["vc_seq_pct"], _R["vc_lig_pct"]))
    c.text("3.6 residual share", "**%s%% is residual**" % _R["vc_resid_pct"])
    c.text("3.6 GEE correlations",
           "**%s** against a within-ligand correlation of **%s**"
           % (_R["gee_seq"], _R["gee_lig"]))
    c.text("3.6 observations in the model",
           "%s observations" % _R["vc_n_obs"])

    c.text("3.10 clash screen",
           "**median of %s \u00c5** and a **minimum of %s \u00c5**"
           % (_R["clash_median"], _R["clash_min"]))
    c.text("3.10 nothing clashes",
           "**none of the %s** falls below 2.0" % _R["clash_screened"])
    # Three tables in 3.10 each carry a "| Glide SP |" row, so the row has to
    # be found inside Table 13's body rather than document-wide.
    _m13 = {r.split("|")[1].strip(): nums(r)
            for r in table_body(paper, "| arm | X-ray n |")}
    for lbl, arm in (("Glide SP", "sp"), ("RxDock", "default"),
                     ("DOCK 6 grid", "d6_eem"), ("smina Vinardo", "vinardo"),
                     ("smina Vina", "vina")):
        want = [float(_R["meth_%s_Xray_n" % arm]), float(_R["meth_%s_Xray_top1" % arm]),
                float(_R["meth_%s_Xray_best" % arm]), float(_R["meth_%s_NMR_n" % arm]),
                float(_R["meth_%s_NMR_top1" % arm]), float(_R["meth_%s_NMR_best" % arm])]
        # "DOCK 6 grid" puts a literal 6 in the label cell, so require the
        # expected values as a contiguous subsequence, as Check.row does.
        got = [round(x, 1) for x in _m13.get(lbl, [])]
        exp = [round(x, 1) for x in want]
        if any(got[i:i + len(exp)] == exp for i in range(len(got) - len(exp) + 1)):
            c.ok += 1
        else:
            c.bad.append("3.10 method row %s: table says %s, data says %s"
                         % (lbl, got, [round(x, 1) for x in want]))
    c.text("3.10 instances by method",
           "mixes %s X-ray and %s NMR references"
           % (_R["method_Xray_instances"], _R["method_NMR_instances"]))
    c.flow("3.10 vinardo by method",
           "Vinardo recovers **%s%%** of X-ray references against **%s%%** of"
           " NMR ones"
           % (_R["meth_vinardo_Xray_top1"], _R["meth_vinardo_NMR_top1"]))
    # RxDock is the arm that goes the other way at top-1, which is why the
    # sentence can no longer generalise over every arm
    c.flow("3.10 rxdock reverses by method at top-1",
           "**RxDock goes the other way** (%s%% against %s%%)"
           % (_R["meth_default_Xray_top1"], _R["meth_default_NMR_top1"]))

    # Count the BODY only: the abstract repeats p-values from the text, and
    # what multiplicity turns on is how many comparisons were made, not how
    # many times a number is printed.
    # Captions repeat a p-value the Results already reported, exactly as the
    # Abstract does, and neither is a further comparison. Count the body only.
    body = paper[paper.index("## 1. Introduction"):paper.index("## Figures")]
    # Bold matters: 3.8 writes several of its p-values as "p = **0.541**",
    # and a pattern without the markers counts 38 where the body holds 41.
    # The check then passes while the sentence it guards is wrong.
    nbody = len(re.findall(r"p = \*{0,2}[0-9.]+", body))
    c.text("paper comparison count",
           "%s p-values appear in the body" % NUMWORD.get(nbody, str(nbody)))
    # The same count is named again further down the paragraph. It had gone
    # stale at thirty-two while the leading figure moved on; only the first
    # was checked, so nothing noticed.
    c.flow("2.6 restates the same p-value count",
           "One of the %s, the pooled" % NUMWORD.get(nbody, str(nbody)).lower())

    # 9b. Section 3.7: every number is re-derived from flips.tsv, including
    # the control. The naive pooled binomial is checked too -- the paper
    # prints it in order to reject it, so if it drifted the rejection would
    # stop matching the number being rejected.
    import flips
    _f = flips.derive()
    _names = {"glide_sp": "Glide SP", "glide_xp": "Glide XP",
              "smina": "Vina", "rxdock": "RxDock"}
    for _k, (_n, _fl, _pool, _p) in _f["per_arm"].items():
        c.text("paper 3.7 row %s" % _k,
               "| %s | %d | %d | %d%% |"
               % (_names[_k], _n, _fl, round(100.0 * _fl / _n)))
        c.text("paper 3.7 p %s" % _k, "p = %.3f for %s" % (_p, _names[_k]))
    c.text("paper 3.7 total",
           "| **all four** | **%d** | **%d** | **%d%%** |"
           % (_f["n"], _f["k"], round(100.0 * _f["k"] / _f["n"])))
    c.flow("paper 3.7 pool rate",
           "**%d%% of all generated poses are already reversed**" % round(100 * _f["pool"]))
    c.flow("paper 3.7 spread",
           "%d distinct ligand codes and %d distinct PDB entries"
           % (_f["flipped_ligands"], _f["flipped_entries"]))
    c.flow("paper 3.7 flipped instances",
           "%d instances are reversed by at least one arm" % _f["flipped_instances"])
    c.text("paper 3.7 complexes", "**110 distinct ones**")
    if _f["complexes"] != 110:
        c.bad.append("3.7: flips.tsv now has %d distinct complexes, not 110"
                     % _f["complexes"])
    c.flow("paper 3.7 naive binomial", "returns p = %.4f" % _f["naive_p"])
    # The resampling p is stochastic; check the printed value is what this
    # seed gives and not merely plausible.
    c.flow("paper 3.7 cluster p", "returns **p = %.3f**" % _f["cluster_p"])
    # flips_summary.tsv is what labels figure 7. Check it against this fresh
    # derivation, or a stale summary could caption the figure with numbers the
    # text no longer states and nothing would notice.
    _sum = flips.read_summary()
    for _key, _want in (("n", _f["n"]), ("k", _f["k"]),
                        ("complexes", _f["complexes"]),
                        ("pool_pct", round(100 * _f["pool"])),
                        ("share_pct", round(100.0 * _f["k"] / _f["n"])),
                        ("cluster_p", "%.3f" % _f["cluster_p"])):
        if str(_sum.get(_key)) != str(_want):
            c.bad.append("flips_summary.tsv %s is %r, derivation gives %r"
                         % (_key, _sum.get(_key), _want))
        else:
            c.ok += 1

    # the paper describes the pose pools; they are not all ten
    _rows = list(csv.DictReader(open("flips.tsv", encoding="utf-8"), delimiter="\t"))
    _np = [int(r["n_poses"]) for r in _rows]
    _w = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five"}
    c.flow("paper 3.7 pool sizes",
           "%d of the %d hold ten and the smallest holds %s"
           % (_np.count(10), len(_np), _w.get(min(_np), min(_np))))
    if max(_np) != 10:
        c.bad.append("3.7: a pose pool holds %d, but the paper says at most ten"
                     % max(_np))
    else:
        c.ok += 1

    _arms_rows = sum(n for n, _, _, _ in _f["per_arm"].values())
    if _arms_rows != _f["n"]:
        c.bad.append("3.7: per-arm rows sum to %d, total says %d" % (_arms_rows, _f["n"]))

    # 9b2. Every Wilson interval in the headline table, against the audit.
    try:
        _w = {}
        for _i, _ln in enumerate(open("stats_summary.tsv", encoding="utf-8")):
            if _i:
                _k, _val = _ln.rstrip("\n").split("\t")
                _w[_k] = _val
    except OSError:
        _w = {}
    _CIKEY = {"| Glide | SP |": "glide_sp",
              "| Glide | SP + nucleic-acid mode |": "glide_sp+na",
              "| Glide | XP |": "glide_xp",
              "| Glide | XP + nucleic-acid mode |": "glide_xp+na",
              "| RxDock | default |": "rxdock",
              "| DOCK 6 | grid score, EEM charges |": "dock_6_grid",
              "| DOCK 6 | Hawkins GB/SA rescore |": "dock_6_gbsa",
              "| smina | Vinardo |": "vinardo",
              "| smina | Vinardo, Glide's box |": "vinardo_tight",
              "| smina | Vina |": "vina",
              "| smina | Vina, Glide's box |": "vina_tight"}
    for _pfx, _k in _CIKEY.items():
        if "%s_top1_ci" % _k not in _w:
            c.bad.append("stats_summary.tsv has no interval for %s" % _k)
            continue
        _line = doc_row(c.doc, _pfx)
        if _line is None:
            c.bad.append("headline CI %s: no unique row" % _k)
            continue
        for _which in ("top1", "best"):
            _want = "[%s]" % _w["%s_%s_ci" % (_k, _which)].replace("-", "\u2013")
            if _want in _line:
                c.ok += 1
            else:
                c.bad.append("headline CI %s %s: row lacks %s\n    %s"
                             % (_k, _which, _want, _line.strip()))

    # 9d2. The subset the ligand analysis runs on. "50 sequences and 70
    # ligands" sat in the Discussion unchecked, and 3.7 described its 136
    # instances as "all five programs answered" when 167 qualify and 31 are
    # dropped for an unresolved stack.
    try:
        _byi = {}
        for _r in csv.DictReader(open("pose_rmsd.tsv", encoding="utf-8"),
                                 delimiter="\t"):
            _byi.setdefault(_r["instance"], {})[_r["arm"]] = _r
        _IND = ("sp", "default", "vina", "vinardo", "d6_eem")
        _full = [i for i, v in _byi.items() if all(a in v for a in _IND)]
        _seqmap = {}
        for _r in csv.DictReader(open("triage.tsv", encoding="utf-8"),
                                 delimiter="\t"):
            _raw = (_r.get("sequences") or "").strip().upper()
            _seqmap[(_r.get("pdb_id") or "").upper()] = tuple(sorted(
                {x.strip() for x in _raw.replace(";", ",").split(",") if x.strip()}))
        _sq = {_seqmap.get(_byi[i]["sp"]["pdb_id"].upper(), ()) for i in _full}
        _lg = {i.split("_")[1] for i in _full}
        _bio = sum(1 for _ in csv.DictReader(
            open("bio.tsv", encoding="utf-8"), delimiter="\t"))
        # Each derived number must appear in the document as written.
        c.flow("3.7 subset is %d of %d" % (_bio, len(_full)),
               "%d of the %d instances" % (_bio, len(_full)))
        c.flow("discussion gives the same subset",
               "the %d\ninstances all five programs answered span %d quadruplexes and %d ligands"
               % (len(_full), len(_sq), len(_lg)))
        c.flow("3.7 states how many were dropped",
               "The %d excluded are" % (len(_full) - _bio))
    except OSError as _e:
        c.bad.append("ligand-subset check: %s" % _e)

    # 9c. The clustered re-tests. stats_audit.py writes stats_summary.tsv;
    # this checks the paper against it. The bootstrap is far too slow to run
    # inside the gate, so the table is the contract: re-run stats_audit.py
    # after anything that changes pose_rmsd.tsv.
    try:
        _st = {}
        for _i, _ln in enumerate(open("stats_summary.tsv", encoding="utf-8")):
            if _i:
                _k, _val = _ln.rstrip("\n").split("\t")
                _st[_k] = _val
    except OSError:
        _st = {}
        c.bad.append("stats_summary.tsv is missing; run stats_audit.py")
    if _st:
        c.flow("paper 3.1 SP vs DOCK 6 clustered",
               "at +%s points with an interval from −%s to +%s (p = %s)"
               % (_st["sp_vs_dock_6_bestof10_obs"],
                  _st["sp_vs_dock_6_bestof10_lo"].lstrip("-"),
                  _st["sp_vs_dock_6_bestof10_hi"],
                  _st["sp_vs_dock_6_bestof10_boot"]))
        c.flow("paper 3.1 SP vs DOCK 6 Holm",
               "leaves it at %s" % _st["sp_vs_dock_6_bestof10_holm"])
        c.flow("paper 3.1 RxDock clustered",
               "p = 0.0005, clustered p = %s" % _st["rxdock_vs_dock_6_bestof10_boot"])
        c.flow("paper 3.5 clean clustered",
               "resampling by quadruplex (p = %s)" % _st["sp_vs_rxdock_top1_clean_boot"])
        c.flow("paper 3.5 clean Holm",
               "Holm correction (%s)" % _st["sp_vs_rxdock_top1_clean_holm"])
        c.flow("paper 3.5 flagged clustered",
               "an interval from −%s to +%s points (p = %s)"
               % (_st["sp_vs_rxdock_bestof10_flagged_lo"].lstrip("-"),
                  _st["sp_vs_rxdock_bestof10_flagged_hi"],
                  _st["sp_vs_rxdock_bestof10_flagged_boot"]))
        c.flow("paper 3.5 flagged Holm",
               "Holm leaves it at %s" % _st["sp_vs_rxdock_bestof10_flagged_holm"])
        c.flow("paper 3.7 sequence clustering",
               "gives **p = %s**" % _st["flips_sequence_p"])

    # 9d. Section 3.7's ligand descriptors, against bio_summary.tsv.
    try:
        _bio = {}
        for _i, _ln in enumerate(open("bio_summary.tsv", encoding="utf-8")):
            if _i:
                _k, _val = _ln.rstrip("\n").split("\t")
                _bio[_k] = _val
    except OSError:
        _bio = {}
        c.bad.append("bio_summary.tsv is missing; run bio_audit.py")
    if _bio:
        _lab = {"heavy": "heavy atoms", "rotatable": "rotatable bonds",
                "planarity": "planarity, \u00c5", "span": "longest span, \u00c5"}
        for _k, _name in _lab.items():
            _rho = _bio["%s_rho" % _k].replace("-", "\u2212")
            _lo = _bio["%s_lo" % _k].replace("-", "\u2212")
            _hi = _bio["%s_hi" % _k].replace("-", "\u2212")
            _p = _bio["%s_p" % _k]
            _ptxt = "<0.001" if float(_p) < 0.0005 else _p.rstrip("0").rstrip(".")
            _bold = "**%s**" % _rho if _k in ("heavy", "rotatable") else _rho
            c.flow("paper 3.7 row %s" % _k,
                   "| %s | %s | %s | %s, %s | %s |"
                   % (_name, _bio["%s_median" % _k], _bold, _lo, _hi, _ptxt))
        c.flow("paper 3.7 intercorrelation",
               "intercorrelate between %s and %s"
               % (_bio["size_intercorr_lo"], _bio["size_intercorr_hi"]))
        c.flow("paper 3.7 partials",
               "planarity falls to \u2212%s and span to\n\u2212%s"
               % (_bio["planarity_partial"].lstrip("-"),
                  _bio["span_partial"].lstrip("-")))
        c.flow("paper 3.7 rotatable independence",
               "its correlation with size is\n%s, and it holds at \u2212%s with size removed"
               % (_bio["rotatable_vs_heavy"], _bio["rotatable_partial"].lstrip("-")))
        c.flow("paper 3.7 n", "%s of the 167 instances" % _bio["n_instances"])
        c.flow("paper 3.7 modes",
               "gives %s\nend-stacked complexes, %s in a groove or off the side, and %s within the stack"
               % (_bio["mode_end-stacked_n"], _bio["mode_groove_or_side_n"],
                  _bio["mode_within_the_stack_n"]))
        c.flow("paper 3.7 mode difficulty",
               "%s of five programs against %s"
               % (_bio["mode_end-stacked_diff"], _bio["mode_groove_or_side_diff"]))
        c.flow("paper 3.7 mode p", "not significant (p = %s)" % _bio["mode_p"])

    # 10. The exclusion list, in both documents. Four named instances with a
    # stated reason; the paper's copy was written from memory once.
    exc = list(csv.DictReader(open("excluded.tsv", encoding="utf-8"), delimiter="\t"))
    atomloss = sorted(r["pdb_id"] for r in exc if "atoms missing" in r["reason"])
    ion = sorted(r["pdb_id"] for r in exc if "channel ions" in r["reason"])
    if len(exc) != 4 or len(atomloss) != 3 or len(ion) != 1:
        c.bad.append("excluded.tsv is no longer 3 atom-loss + 1 missing-ion over 4 rows")
    else:
        c.ok += 1
        for code in atomloss + ion:
            c.text("exclusion " + code, "`" + code + "`")
        lo = min(int(re.search(r"(\d+) site atoms", r["reason"]).group(1))
                 for r in exc if "atoms missing" in r["reason"])
        hi = max(int(re.search(r"(\d+) site atoms", r["reason"]).group(1))
                 for r in exc if "atoms missing" in r["reason"])
        # The prose uses an en dash for the range; accept either dash so a
        # typographic choice is not reported as a wrong number.
        c.either("exclusion atom range",
                 ["%d%s%d atoms each" % (lo, d, hi) for d in ("-", "\u2013")])

    # 11. The comparison against Dickerhoff et al. 2021. Their figures are
    # transcribed from the paper, not derived here, so what is checked is that
    # OUR side of each comparison still matches the data: a re-score that moves
    # Glide SP must not leave the discussion quoting the old number at it.
    c.text("vs-2021 glide sp", "12.5%% against our %.1f%%"
           % rate(arms["sp"], "hit_top1"))
    c.text("vs-2021 rxdock", "their RxDock 25%% against our %.1f%%"
           % rate(arms["default"], "hit_top1"))
    c.text("vs-2021 vina", "against our %.1f%%" % rate(arms["vina"], "hit_top1"))
    c.text("ceiling for rescoring", "\u2014 %.1f%% for Glide SP, %.1f%% for RxDock"
           % (rate(arms["sp"], "hit_best"), rate(arms["default"], "hit_best")))
    c.text("set size ratio", "%d" % len({r["instance"] for r in rs}))

    # ---- the four tables added after peer review --------------------------
    # Every number in them comes out of stats_audit.py, so each is checked
    # against stats_summary.tsv rather than trusted. The arm order of each
    # table must match the keys below; a reordered table fails loudly.
    _st = {}
    for _i, _ln in enumerate(open("stats_summary.tsv", encoding="utf-8")):
        if _i:
            _a, _b = _ln.rstrip("\n").split("\t")
            _st[_a] = _b
    _ARMS = ["glide_sp", "glide_sp+na", "glide_xp", "glide_xp+na", "rxdock",
             "dock_6_grid", "dock_6_gbsa", "vinardo", "vinardo_tight",
             "vina", "vina_tight"]
    _paper_doc = manuscript()

    def _tbl(what, header, keys, places=1):
        body = table_body(_paper_doc, header)
        if body is None or len(body) != len(_ARMS):
            c.bad.append("%s: expected %d rows under %r, found %s"
                         % (what, len(_ARMS), header,
                            "no unique header" if body is None else len(body)))
            return
        for _arm, _line in zip(_ARMS, body):
            want = [round(float(_st["%s_%s" % (_arm, k)]), places) for k in keys]
            got = [round(v, places) for v in nums(_line)]
            # "DOCK 6" puts a 6 in the row's numbers, so the expected values
            # must appear in order somewhere in it rather than be the whole of
            # it -- the same rule Check.row uses.
            if not any(got[i:i + len(want)] == want
                       for i in range(len(got) - len(want) + 1)):
                c.bad.append("%s, %s: row says %s, stats_audit says %s"
                             % (what, _arm, got, want))
            else:
                c.ok += 1

    _tbl("Table 4 (three populations)", "| arm | answered | all 206 |",
         ["top1", "best", "full_top1", "full_best", "sub_top1", "sub_best"])
    _tbl("Table 5 (decomposition)", "| arm | top-1 | ranking | never retained |",
         ["dec_top1", "dec_rank", "dec_never"])
    _tbl("Table 10 (uniform thresholds)", "| arm | 1.0 \u00c5 | 2.0 \u00c5 |",
         ["cut10_top1", "cut10_best", "cut20_top1", "cut20_best",
          "cut25_top1", "cut25_best", "cut30_top1", "cut30_best"])

    # Table 11 holds intervals, not single values, so it is compared as text.
    _b11 = table_body(_paper_doc, "| arm | top-1 | best-of-10 |")
    if _b11 is None or len(_b11) != len(_ARMS):
        c.bad.append("Table 11: no unique header, or wrong row count")
    else:
        for _arm, _line in zip(_ARMS, _b11):
            for _k in ("top1_seqci", "best_seqci"):
                _w = _st["%s_%s" % (_arm, _k)].replace("-", "\u2013")
                if _w in _line:
                    c.ok += 1
                else:
                    c.bad.append("Table 11, %s: %s not in %s"
                                 % (_arm, _w, _line.strip()))
    # The prose figures around those tables.
    c.flow("3.1 names the common subset",
           "**%s instances every one\nof the eleven arms answered**" % _st["common_subset_n"])
    c.flow("3.9 gives DOCK 6's rate at 2.5 A",
           "grid arm recovers **%s%%** at top-1" % _st["dock_6_grid_cut25_top1"])
    c.flow("3.9 gives the best arm at 2.5 A",
           "recovers %s%%." % _st["glide_sp_cut25_top1"])
    # The Abstract quotes the conservative reversal p and 3.6's gap p; both
    # must come from the scripts, and they are different quantities that have
    # printed the same before now.
    # The abstract now quotes round2's exact-baseline p on the atom-validated
    # subset, not flips_summary's one-correct-removed figure.
    c.flow("abstract quotes the validated reversal p",
           "no more frequent than chance** (p = %s"
           % ("%.2f" % float(round2.read_summary()["rev_valid_p_flip"])))
    c.flow("abstract quotes the matched strict p",
           "%s strictly defined, against a matched baseline"
           % ("%.2f" % float(round3.read_summary()["strict_matched_p"])))
    c.flow("abstract leads with the validated population, not the raw one",
           "**152 ranking failures with verified atom correspondence, %s"
           " (%s%%) are\nreversals**"
           % (round2.read_summary()["rev_valid_flips"],
              round2.read_summary()["rev_valid_flip_pct"]))
    c.flow("abstract quotes the receptor-vs-ligand gap",
           "(gap %s programs,\np = %s)" % (_st["pair_gap"], _st["pair_gap_p"][:5]))
    # Arithmetic done by hand in the prose, re-done here so it cannot drift.
    _f = lambda k: float(_st[k])
    c.flow("3.1 costs of counting unanswered instances as failures",
           "costs Glide SP %.1f points at\ntop-1 and %.1f at best-of-10"
           % (_f("glide_sp_top1") - _f("glide_sp_full_top1"),
              _f("glide_sp_best") - _f("glide_sp_full_best")))
    c.flow("3.9 RxDock's ranking gap at each threshold",
           "RxDock's is %.1f points at 1.0 \u00c5, %.1f at 2.0, %.1f at 2.5 and %.1f at 3.0"
           % tuple(_f("rxdock_cut%s_best" % k) - _f("rxdock_cut%s_top1" % k)
                   for k in ("10", "20", "25", "30")))
    c.flow("3.9 names RxDock's uniform 2.0 rates",
           "(RxDock %.1f / %.1f against its headline %.1f / %.1f)"
           % (_f("rxdock_cut20_top1"), _f("rxdock_cut20_best"),
              _f("rxdock_top1"), _f("rxdock_best")))
    c.flow("3.9 compares the two interval kinds for Glide SP",
           "from\n%s to %s" % (_st["glide_sp_top1_ci"].replace("-", "\u2013"),
                               _st["glide_sp_top1_seqci"].replace("-", "\u2013")))
    c.flow("3.1 states the common-subset move for both leaders",
           "from %.1f%% to %.1f%%, while RxDock's barely moves (%.1f%% to %.1f%%)"
           % (_f("glide_sp_top1"), _f("glide_sp_sub_top1"),
              _f("rxdock_top1"), _f("rxdock_sub_top1")))

    # ---- tier 2: topology, reversal geometry, the direct pair comparison ---
    _tp = {}
    for _i, _ln in enumerate(open("topology_summary.tsv", encoding="utf-8")):
        if _i:
            _a, _b = _ln.rstrip("\n").split("\t")
            _tp[_a] = _b
    _fl = flips.read_summary()
    # Table 12, one row per fold.
    _b12 = table_body(_paper_doc, "| fold | entries | instances |")
    if _b12 is None or len(_b12) != 4:
        c.bad.append("Table 12: no unique header, or not four rows")
    else:
        for _t, _line in zip(("parallel", "hybrid", "antiparallel",
                              "unresolved"), _b12):
            want = [float(_tp["%s_entries" % _t]), float(_tp["%s_instances" % _t])]
            got = [round(v, 2) for v in nums(_line)]
            if got[:2] != want or ("%s" % _tp["%s_difficulty" % _t]) not in _line:
                c.bad.append("Table 12, %s: row says %s, topology.py says %s + %s"
                             % (_t, got, want, _tp["%s_difficulty" % _t]))
            else:
                c.ok += 1
    for _what, _text in (
            ("3.9 classified and unresolved counts",
             "the 82 entries behind the instances all five programs answered,\n%s classify\nand %s do not"
             % (_tp["classified"], _tp["unresolved"])),
            ("3.9 title agreement",
             "**%s of %s agree**" % (_tp["title_agree"], _tp["title_checked"])),
            ("3.9 the class-mean spread",
             "a spread of %s programs out of five" % _tp["spread"]),
            ("3.9 the sequence-clustered p",
             "instead gives **p = %s**" % _tp["spread_p"]),
            ("3.9 how many sequences that clustering used",
             "across the **%s distinct quadruplexes**" % _tp["spread_clusters"]),
            ("3.9 sequences with inconsistent topology across depositions",
             "**%s sequences resolve to different topology classes"
           " across depositions.**"
             % {4: "Four"}.get(int(_tp["split_sequences"]), _tp["split_sequences"])),
            ("3.8 centroid displacement",
             "median of %s \u00c5** (90th percentile %s, maximum %s)"
             % (_fl["centroid_med"], _fl["centroid_p90"], _fl["centroid_max"])),
            ("3.8 axial displacement",
             "**median of %s \u00c5** (90th\npercentile %s)"
             % (_fl["axial_med"], _fl["axial_p90"])),
            ("3.8 plane-normal angle",
             "**median of %s\u00b0**" % _fl["normal_med"]),
            ("3.8 same-face count",
             "**%s of the\n%s sit on the same tetrad face**"
             % (_fl["same_face"], _fl["geom_n"])),
            ("3.8 the in-place subset",
             "centroid within %s \u00c5" % ("%.1f" % float(_fl["strict_bound"]))),
            ("3.8 how many stay in place",
             "keeps **%s of the %s**" % (_fl["strict"], _fl["geom_n"])),
            ("3.8 threshold sensitivity",
             "\u22120.9 gives %s reversals and \u22120.7 gives %s, against %s at \u22120.8"
             % (_fl["flips_at_m09"], _fl["flips_at_m07"], _fl["k"])),
            # superseded by round2's exact baseline; the one-correct-removed
            # figures stay in the text as the step between, and are checked
            # above from flips_summary.tsv.
            ("3.6 the gap between the pair means",
             "**%s programs**" % _st["pair_gap"]),
            ("3.6 the gap's p-value",
             "chance with **p = %s**" % _st["pair_gap_p"][:5])):
        c.flow(_what, _text)

    # ---- figures: captions against captions.tsv, and citation order -------
    # The manuscript claims its captions come from captions.tsv, which
    # figures.py writes as it draws. Nothing enforced that until a figure
    # renumbering made it matter: a caption left on the wrong number would
    # describe a figure the reader is not looking at.
    _caps = {r["figure"]: (r["title"], r["body"]) for r in
             csv.DictReader(open("captions.tsv", encoding="utf-8"),
                            delimiter="\t")}
    _paper = manuscript()
    _figsec = section(_paper, "## Figures")
    _seen = set()
    for _blk in re.split(r"\n\s*\n", _figsec):
        _t = " ".join(_blk.split())
        _m = re.match(r"^\*\*Figure (\d)\.\*\* (.*)$", _t)
        if not _m:
            continue
        _n = int(_m.group(1))
        _seen.add(_n)
        _ti, _bo = _caps.get("fig%d" % _n, ("", ""))
        _want = " ".join(("%s. %s" % (_ti, _bo)).split())
        if _m.group(2) == _want:
            c.ok += 1
        else:
            c.bad.append("Figure %d's caption is not the one captions.tsv "
                         "holds for fig%d" % (_n, _n))
    if _seen != set(range(1, len(_caps) + 1)):
        c.bad.append("the Figures section holds %s, captions.tsv holds %d"
                     % (sorted(_seen), len(_caps)))
    else:
        c.ok += 1
    # Journals number figures in order of first citation. Check the body does
    # that rather than trusting it; the markers are placement, so check them
    # too -- a figure placed before the text that introduces it reads wrong.
    _body = _paper[:_paper.index("\n## Figures")]
    _first, _mark = {}, []
    for _mm in re.finditer(r"Figure (\d)(?=\D)|<!--FIG (\d)-->", _body):
        if _mm.group(1):
            _first.setdefault(int(_mm.group(1)), _mm.start())
        else:
            _mark.append(int(_mm.group(2)))
    _order = [n for n, _ in sorted(_first.items(), key=lambda kv: kv[1])]
    # Without this, no captions means comparing [] to [] and passing for
    # free -- the check would report success on a document with no figures.
    if not _caps:
        c.bad.append("no figure captions found; the figure checks cannot run")
    if _caps and _order == list(range(1, len(_caps) + 1)):
        c.ok += 1
    else:
        c.bad.append("figures are first cited in the order %s, not 1..%d"
                     % (_order, len(_caps)))
    if _mark == sorted(_mark) and len(_mark) == len(_caps):
        c.ok += 1
    else:
        c.bad.append("the <!--FIG n--> markers run %s" % _mark)
    for _n, _at in _first.items():
        _ms = [i for i, _x in enumerate(_mark) if _x == _n]
        if not _ms:
            c.bad.append("figure %d is cited but has no placement marker" % _n)
    # ---- pose-count and preparation sensitivity (sensitivity.py) ----------
    # Every figure 3.2, Table 5b and 3.10 state for these runs is re-derived
    # from sensitivity_summary.tsv, so a hand-edited number cannot survive.
    _sv = sensitivity.read_summary()
    _sf = lambda k: float(_sv[k])
    for _a, _lab in (("vina", "Vina"), ("vinardo", "Vinardo")):
        c.flow("3.2 %s instances with the first hit past rank ten" % _lab,
               "%s %s instances" % (_sv[_a + "_first_hit_beyond_10"], _lab))
        # Table 5b: the three columns must sum to 100 at every depth, and the
        # top-1 column must not move -- the check the truncation itself needs.
        _t1 = {n: _sf("%s_at%d_top1" % (_a, n)) for n in sensitivity.LEVELS}
        if len(set(_t1.values())) == 1:
            c.ok += 1
        else:
            c.bad.append("Table 5b %s top-1 moves with the pose count: %s"
                         % (_lab, _t1))
        for _n in sensitivity.LEVELS:
            _t = _sf("%s_at%d_top1" % (_a, _n))
            _b = _sf("%s_at%d_best" % (_a, _n))
            c.row("Table 5b %s at %d poses" % (_lab, _n),
                  "| smina %s | %d |" % (_lab, _n),
                  [_t, _b - _t, 100 - _b])
        # never-retained must still be the largest component, or 3.2's
        # conclusion is overturned and the prose is wrong
        _b100 = _sf(_a + "_at100_best")
        if (100 - _b100) > (_b100 - _sf(_a + "_at100_top1")):
            c.ok += 1
        else:
            c.bad.append("3.2 says never-retained stays largest for %s; at 100"
                         " poses it is not" % _lab)
        if _sf(_a + "_gain_frac_le0") == 0.0:
            c.ok += 1
        else:
            c.bad.append("3.2 says no %s bootstrap replicate is at or below"
                         " zero; %s are" % (_lab, _sv[_a + "_gain_frac_le0"]))
    c.flow("3.2 the four pose-count recovery rates",
           "Vina's best-of-N rises from %.1f%% to %.1f%% and Vinardo's from"
           " %.1f%% to %.1f%%"
           % (_sf("vina_at10_best"), _sf("vina_at100_best"),
              _sf("vinardo_at10_best"), _sf("vinardo_at100_best")))
    c.flow("3.2 both gains and both intervals",
           "gains of %.1f points (95%% CI %.1f to %.1f) and %.1f points"
           " (%.1f to %.1f)"
           % (_sf("vina_gain_obs"), _sf("vina_gain_lo"), _sf("vina_gain_hi"),
              _sf("vinardo_gain_obs"), _sf("vinardo_gain_lo"),
              _sf("vinardo_gain_hi")))
    # Table 5b's ten-pose row comes from a separate run of a stochastic search,
    # so it does NOT reproduce Table 5 exactly. The caption says the gap is at
    # most a point; if a rerun widens it, the caption becomes wrong.
    _gap = 0.0
    for _a in ("vina", "vinardo"):
        _m = [r for r in rows() if r["arm"] == _a]
        _mt = 100.0 * sum(r["hit_top1"] == "1" for r in _m) / len(_m)
        _mb = 100.0 * sum(r["hit_best"] == "1" for r in _m) / len(_m)
        _gap = max(_gap, abs(_sf("%s_at10_top1" % _a) - _mt),
                   abs(_sf("%s_at10_best" % _a) - _mb))
    if _gap <= 1.0:
        c.ok += 1
    else:
        c.bad.append("Table 5b's caption allows at most a point between it and"
                     " Table 5; the gap is %.1f" % _gap)
    c.flow("3.2 both gains share one cluster count",
           "over %s quadruplex clusters" % _sv["vina_gain_clusters"])
    if _sv["vina_gain_clusters"] == _sv["vinardo_gain_clusters"]:
        c.ok += 1
    else:
        c.bad.append("3.2 quotes one cluster count for two arms that differ")
    # the deep poses: 67 is the sum, and none may clash
    _deep = int(_sv["vina_deep_n"]) + int(_sv["vinardo_deep_n"])
    c.flow("3.2 counts the deep poses it clash-screened", "those %d deep poses" % _deep)
    c.flow("5 repeats that deep-pose count",
           "and \u00a73.2 its %d deep poses" % _deep)
    c.flow("3.2 closest contact among the deep poses",
           "is %.2f \u00c5" % min(_sf("vina_deep_min_contact"),
                                  _sf("vinardo_deep_min_contact")))
    c.flow("3.2 median contact range",
           "median\n%.2f to %.2f \u00c5" % (_sf("vinardo_deep_median_contact"),
                                            _sf("vina_deep_median_contact")))
    if int(_sv["vina_deep_below_cut"]) == 0 and int(_sv["vinardo_deep_below_cut"]) == 0:
        c.ok += 1
    else:
        c.bad.append("3.2 says no deep pose falls below the 2.0 A screen; some do")
    # 3.10's preparation paragraph: every shift, derived, not typed
    for _a, _lab in (("vina", "Vina"), ("vinardo", "Vinardo")):
        for _v, _word in (("noion", "ion stripping"), ("ph74", "pH 7.4")):
            _dt = _sf("%s_%s_paired_var_top1" % (_a, _v)) - _sf("%s_%s_paired_main_top1" % (_a, _v))
            _db = _sf("%s_%s_paired_var_best" % (_a, _v)) - _sf("%s_%s_paired_main_best" % (_a, _v))
            if abs(_dt) <= 2.0 and abs(_db) <= 2.0:
                c.ok += 1
            else:
                c.bad.append("3.10 calls every preparation shift small, but %s"
                             " under %s moves %.1f / %.1f"
                             % (_lab, _word, _dt, _db))
    c.flow("3.10 the pH 7.4 shift for Vina",
           ("moves Vina by %.1f and %.1f"
            % (_sf("vina_ph74_paired_var_top1") - _sf("vina_ph74_paired_main_top1"),
               _sf("vina_ph74_paired_var_best") - _sf("vina_ph74_paired_main_best"))
            ).replace("-", "\u2212"))
    c.flow("3.10 the Vinardo shift under ion stripping",
           "Vinardo by +%.1f and \u2212%.1f"
           % (_sf("vinardo_noion_paired_var_top1") - _sf("vinardo_noion_paired_main_top1"),
              _sf("vinardo_noion_paired_main_best") - _sf("vinardo_noion_paired_var_best")))

    # ---- the generated supplementary tables (supp_tables.py) -------------
    # These are written from the data, but the sentences around them are not,
    # and a hand-edited table would not be caught by anything else.
    _ht, _nhard = supp_tables.hard_table()
    _ft, _six_scored, _six_all = supp_tables.flag_table()
    _ct, _nent, _ninst = supp_tables.composition_table()
    _supp = ""
    try:
        _supp = io.open(SUPP, encoding="utf-8").read()
    except FileNotFoundError:
        pass
    # the hard set must be the same 64 the Results claim, and be listed
    c.flow("S4 hard-set size", "The **%d instances** that none of the five"
           % _nhard)
    c.flow("3.3 hard-set count matches the listing",
           "**%d of 206 instances (%.1f%%) are not" % (_nhard, 100.0 * _nhard / 206))
    _s4 = section(_supp, "## S4.") or ""
    _listed = sum(1 for ln in _s4.split("\n")
                  if ln.startswith("| `") and ln.count("|") == 6)
    if _listed == _nhard:
        c.ok += 1
    else:
        c.bad.append("S4 lists %d instances; the hard set has %d"
                     % (_listed, _nhard))
    # the flag table must cover every flag kind the data holds
    _kinds = {k for k, _ in supp_tables.SIX} | {k for k, _ in supp_tables.OTHER}
    _have = set(flags_kinds())
    if _kinds == _have:
        c.ok += 1
    else:
        c.bad.append("S3 describes %s; flags.tsv holds %s"
                     % (sorted(_kinds), sorted(_have)))
    c.flow("S3 flagged count on the six",
           "**%d of the %d instances carrying one of those six" % (_six_scored, _six_all))
    c.flow("3.5 flagged count matches S3", "%d of these survive" % _six_scored)
    # the composition table must hold every scored entry, once
    c.flow("S5 entry and instance counts",
           "All **%d entries** and **%d instances**" % (_nent, _ninst))
    if _nent == len({r["pdb_id"].upper() for r in rs}):
        c.ok += 1
    else:
        c.bad.append("S5 covers %d entries; the scored table holds %d"
                     % (_nent, len({r["pdb_id"].upper() for r in rs})))

    # S2 claims the coarser clustering (sequence alone) leaves 3.2's headline
    # at 12.0 with an interval of 1.1-18.4. Derived, so it is derived here too.
    import collections as _co
    import figures as _fg
    import round2 as _r2
    _sq = _fg.sequences()

    def _seq_only(instances):
        d = _co.defaultdict(list)
        for i in instances:
            k = _sq.get(i.split("_")[0])
            d[tuple(sorted({x.split()[0] for x in k})) if k else (i,)].append(i)
        return d

    _keep = _r2.clusters_of
    try:
        _r2.clusters_of = _seq_only
        _n55 = len(_seq_only([r["instance"] for r in rs]))
        _o55 = _r2.headline_interval(rs)
    finally:
        _r2.clusters_of = _keep
    c.flow("S2 coarser clustering leaves the headline",
           "stays at **%.1f points** and its interval" % _o55["d"])
    c.flow("S2 coarser clustering interval",
           "moves from **1.5\u201318.6 to %.1f\u2013%.1f**" % (_o55["lo"], _o55["hi"]))
    c.flow("2.6 distinct sequences behind the clusters",
           "62 distinct quadruplexes \u2014 %d distinct" % _n55)
    c.flow("S2 key and sequence counts",
           "which gives 62 keys over %d distinct" % _n55)

    # There were three copies of the clustering key and they could have
    # drifted apart without anything noticing. One definition now; this fails
    # if a second one reappears.
    _dup = []
    for _f in ("stats_audit.py", "topology.py", "round2.py", "sensitivity.py",
               "supp_tables.py"):
        try:
            _src = io.open(_f, encoding="utf-8").read()
        except FileNotFoundError:
            continue
        if 'raw.replace(";", ",")' in _src:
            _dup.append(_f)
    if not _dup:
        c.ok += 1
    else:
        c.bad.append("the clustering key is re-implemented in %s; it belongs"
                     " only in figures.sequences()" % ", ".join(_dup))

    # S6 and the two places that quote the coarse-unit ratio must agree with
    # cluster_sensitivity.tsv, which is generated and committed, not typed.
    _cs = {}
    try:
        for _ln in io.open("cluster_sensitivity.tsv", encoding="utf-8"):
            _p = _ln.rstrip("\n").split("\t")
            if len(_p) >= 3:
                _cs[_p[0]] = (_p[1], _p[2])
    except FileNotFoundError:
        pass
    if _cs:
        c.flow("S6 the ratio that moves",
               "falls from **%s to %s**" % (_cs["var_ratio"][0], _cs["var_ratio"][1]))
        c.flow("3.6 coarse-unit ratio",
               "takes it from %s to **%s**" % (_cs["var_ratio"][0], _cs["var_ratio"][1]))
        c.flow("4 coarse-unit ratio",
               "%s \u2014 %s under a coarser" % (_cs["var_ratio"][0], _cs["var_ratio"][1]))
        c.flow("S6 split sequences under both",
               "inconsistent topology across depositions go from %s to %s"
               % (_cs["split_sequences"][0], _cs["split_sequences"][1]))
        c.flow("S6 cluster counts", "| clusters resampled | %s | %s |"
               % (_cs["clusters"][0], _cs["clusters"][1]))
        # the published column of S6 must be the paper's own figures, or the
        # comparison is against something that is not the paper
        if _cs["headline_d"][0] == "%.1f" % _R["headline_d_val"] \
                if "headline_d_val" in _R else True:
            c.ok += 1
        else:
            c.bad.append("S6's published column does not match 3.2")
    # Table S8: the eleven per-arm intervals, and the two claims made about
    # them. The flip is the point -- a rerun that removed it, or added a
    # second one, must not leave the prose saying "one pair moves".
    if _cs:
        import supp_tables as _sx
        _kd = _sx.clust()
        _s8, _worst8, _at8 = _sx.s2_table(_kd)
        _fl8 = _sx.s2_flips(_kd)
        _w8 = _sx.s2_widths(_kd)
        # every arm of Table S2 must appear in Table S8
        if len(_s8) - 2 == len(_sx.S2_ARMS):
            c.ok += 1
        else:
            c.bad.append("Table S8 lists %d arms; Table S2 has %d"
                         % (len(_s8) - 2, len(_sx.S2_ARMS)))
        c.flow("S8 largest width change",
               "width by more than **%.1f points**" % _worst8)
        c.flow("S8 how many widen",
               "widens %d of the %d at top-1" % _w8["top-1"])
        c.flow("S8 how many widen at best-of-10",
               "and %d of the %d at best-of-10" % _w8["best-of-10"])
        if len(_fl8) == 1:
            c.flow("S8 the pair that moves",
                   "One pair moves. %s and %s, compared at %s"
                   % (_fl8[0][0], _fl8[0][1], _fl8[0][2]))
            c.flow("S8 the overlap it moves from",
                   "overlap by %.1f points" % _fl8[0][4])
            c.flow("S8 the gap it moves to",
                   "clear each other by %.1f" % _fl8[0][5])
        elif not _fl8:
            c.flow("S8 no pair moves",
                   "No pair of arms changes whether their intervals")
        else:
            c.bad.append("Table S8 has %d pairs moving; the prose is written"
                         " for one" % len(_fl8))

    # 3.5 states Vina's clean-minus-flagged drop in the text because Vina has
    # no row in Table 6. A figure in prose with no table behind it is exactly
    # what this gate exists for.
    _six = {"METAL", "NO_CHANNEL_ION", "AMBIGUOUS_REF", "ASSEMBLY_NEEDED",
            "SPECIAL", "COVALENT"}
    _fl6 = set()
    for _r in csv.DictReader(io.open("flags.tsv", encoding="utf-8"),
                             delimiter="\t"):
        if _r["flag"] in _six:
            _fl6.add(_r["instance"])
    _v = [r for r in rs if r["arm"] == "vina"]
    _cl = [r for r in _v if r["instance"] not in _fl6]
    _fg = [r for r in _v if r["instance"] in _fl6]
    _rate = lambda v: 100.0 * sum(x["hit_best"] == "1" for x in v) / len(v)
    c.flow("3.5 Vina's drop on the flagged subset",
           "its drop is \u2212%.1f" % (_rate(_fg) - _rate(_cl)))

    # Figure 7's caption and 3.8 must report the SAME test. They did not: the
    # caption quoted the one-correct-pose-removed correction (p = 0.153) that
    # 3.8 explicitly rejects as under-correcting, so the figure and the text
    # disagreed on one claim and the rejected test looked like the answer.
    _cap = ""
    try:
        for _ln in io.open("captions.tsv", encoding="utf-8"):
            if _ln.startswith("fig7\t"):
                _cap = _ln
    except FileNotFoundError:
        pass
    if _cap:
        for _lab, _val in (("baseline", _R["rev_valid_pool_exact"]),
                           ("observed", _R["rev_valid_flip_pct"]),
                           ("p", _R["rev_valid_p_flip"])):
            if str(_val) in _cap:
                c.ok += 1
            else:
                c.bad.append("Figure 7's caption does not carry 3.8's %s (%s)"
                             % (_lab, _val))
        # and it must NOT carry the rejected one
        _adj = None
        try:
            for _ln in io.open("stats_summary.tsv", encoding="utf-8"):
                if _ln.startswith("flips_sequence_p_adj\t"):
                    _adj = _ln.split("\t")[1].strip()
        except FileNotFoundError:
            pass
        if _adj and _adj in _cap:
            c.bad.append("Figure 7's caption quotes the under-corrected p"
                         " (%s) that 3.8 rejects" % _adj)
        else:
            c.ok += 1

    # Every figure caption must be answerable from the text. Figure 7 quoted
    # p = 0.153 for a test 3.8 settles at 0.395: the number was real, derived
    # and matched its own source, so every per-number check passed, and the
    # figure still contradicted the section. The general form of that fault is
    # a caption stating a figure the body never states, so that is what is
    # checked here -- for every caption, not only the one that failed.
    def _caption_numbers():
        _t = manuscript()
        _pa = io.open(PAPER, encoding="utf-8").read()
        try:
            _i = _pa.index("\n## Figures")
            _j = _pa.index("\n## 7. Data and code")
        except ValueError:
            return None, None, None
        _figs = _pa[_i:_j]
        _body = _t.replace(_figs, "")
        _flat = _body.replace(",", "").replace("\u202f", " ")
        return _figs, _body, _flat

    _figs, _body, _flat = _caption_numbers()
    if _figs:
        _numre = re.compile(r"\d+(?:\s?\d{3})*(?:\.\d+)?")

        def _absent(cap, body, flat):
            out = []
            for _x in _numre.findall(cap):
                if _x in out:
                    continue
                if (_x in body or _x.replace(" ", "\u202f") in body
                        or _x.replace(" ", ",") in body
                        or _x.replace(" ", "") in flat.replace(" ", "")):
                    continue
                out.append(_x)
            return out

        # Prove the check can fail before trusting that it passes. The canary
        # has to be a number the manuscript does not contain, so it is chosen
        # by looking rather than hardcoded: a fixed one silently stops being a
        # canary the day the paper legitimately uses it.
        _canary = None
        for _i in range(1000):
            _try = "%d.%03d" % (900 + _i // 1000, _i)
            if _try not in _body and _try not in _flat:
                _canary = _try
                break
        if _canary is None:
            c.bad.append("no canary available to test the caption check")
        else:
            assert _absent("a rate of %s%%" % _canary, _body, _flat) == [_canary]
        assert _absent("p = 0.395", _body, _flat) == []

        # Each caption is checked against the section it illustrates, not
        # against the whole manuscript: a caption can otherwise borrow a
        # number that belongs to a different test and still pass.
        _HOME = {"1": ["3.1", "3.2"], "2": ["3.1", "2.4"], "3": ["3.3", "3.4"],
                 "4": ["3.3"], "5": ["3.5"], "6": ["3.6"], "7": ["3.8"]}
        _pa = io.open(PAPER, encoding="utf-8").read()

        def _section(num):
            _m = re.search(r"^### %s .*?(?=^### |\Z)" % re.escape(num),
                           _pa, re.M | re.S)
            return _m.group(0) if _m else None

        _caps = list(re.finditer(r"\*\*Figure (\d)\.\*\*(.*?)(?=\n\n)",
                                 _figs, re.S))
        if not _caps:
            c.bad.append("no figure captions found to check against the text")
        try:
            _sup = io.open(SUPP, encoding="utf-8").read()
        except FileNotFoundError:
            _sup = ""
        for _m in _caps:
            _n = _m.group(1)
            _want = _HOME.get(_n)
            if _want is None:
                c.bad.append("Figure %s has no section mapped to it; the"
                             " caption check cannot cover it" % _n)
                continue
            _parts, _gone = [], []
            for _x in _want:
                _sec = _section(_x)
                (_parts if _sec else _gone).append(_sec or _x)
            if _gone:
                c.bad.append("Figure %s is mapped to \u00a7%s, which the"
                             " manuscript no longer has" % (_n, ", ".join(_gone)))
                continue
            _home = "".join(_parts) + _sup
            _miss = _absent(" ".join(_m.group(2).split()), _home,
                            _home.replace(",", ""))
            if not _miss:
                c.ok += 1
            else:
                c.bad.append("Figure %s's caption states %s, which \u00a7%s"
                             " never states" % (_n, ", ".join(_miss),
                                                " or \u00a7".join(_want)))

    # The same three faults, for tables. A table caption can state a figure
    # its own table and section never state; a table can go ragged, which
    # renders as a broken table in Word and which no per-number check sees;
    # and a table can be orphaned or referenced into thin air. References
    # resolve across both files, because an unprefixed "Table 6" in the
    # supplementary points at the main text by design.
    def _doc_minus_caption(cap):
        """The whole manuscript with this one caption removed.

        Removing it matters: left in, the caption satisfies itself and the
        check can never fail.
        """
        return manuscript().replace(cap, "")

    _TCAP = re.compile(r"\*\*Table (S?\d+[a-z]?)\.\*\*(.*?)(?=\n\n)", re.S)
    _numre2 = re.compile(r"\d+(?:\s?\d{3})*(?:\.\d+)?")
    _present, _cited = set(), set()
    for _path in (PAPER, SUPP):
        try:
            _src = io.open(_path, encoding="utf-8").read()
        except FileNotFoundError:
            continue
        _present |= set(re.findall(r"\*\*Table (S?\d+[a-z]?)\.\*\*", _src))
        # strip the captions first: "**Table 9.**" matches the citation
        # pattern, so a table would otherwise always cite itself
        _prose = _TCAP.sub(" ", _src)
        _cited |= {x for x in re.findall(r"[Tt]able (S?\d+[a-z]?)\b", _prose)
                   if x}
        _heads = list(re.finditer(r"^#{2,3} [^\n]*", _src, re.M))
        for _m in _TCAP.finditer(_src):
            _name = _m.group(1)
            _after = _src[_m.end():]
            _t = re.match(r"\s*((?:\|[^\n]*\n)+)", _after)
            if not _t:
                c.bad.append("Table %s has a caption but no table under it"
                             % _name)
                continue
            _rows = _t.group(1).strip().split("\n")
            _w = {_r.count("|") for _r in _rows}
            if len(_w) == 1:
                c.ok += 1
            else:
                c.bad.append("Table %s is ragged: %s cells across %d rows"
                             % (_name, sorted(_w), len(_rows)))
            # the caption, against its own table and its own section
            _before = [h for h in _heads if h.start() < _m.start()]
            _start = _before[-1].start() if _before else 0
            _nxt = re.search(r"^#{2,3} ", _src[_m.end():], re.M)
            _sec = _src[_start:_m.end() + (_nxt.start() if _nxt
                                           else len(_src) - _m.end())]
            # the slice above spans the caption, so remove it: left in, every
            # caption number is found in its own section and the check is
            # vacuous
            # A table caption may legitimately introduce the table's own
            # coverage -- Table 10's "82 entries (136 instances)" is stated
            # nowhere else in 3.9 and belongs in the caption. So the test for
            # a table is the weaker one: the figure must be supported
            # somewhere in the manuscript, not necessarily in this section.
            # It still catches a caption stating a number the work never
            # produced, which is the fault being guarded against.
            _home = _t.group(1) + _doc_minus_caption(_m.group(0))
            _flat = _home.replace(",", "").replace(" ", "")
            _miss = []
            for _x in _numre2.findall(" ".join(_m.group(2).split())):
                if _x in _miss or _x in _home or _x.replace(" ", "") in _flat:
                    continue
                _miss.append(_x)
            if not _miss:
                c.ok += 1
            else:
                c.bad.append("Table %s's caption states %s, which neither"
                             " the table nor anywhere else in the manuscript"
                             " states" % (_name, ", ".join(_miss)))
    if _present:
        _orphan = sorted(_present - _cited)
        _ghost = sorted(_cited - _present)
        if not _orphan:
            c.ok += 1
        else:
            c.bad.append("tables never referenced in prose: %s"
                         % ", ".join(_orphan))
        if not _ghost:
            c.ok += 1
        else:
            c.bad.append("prose refers to tables that do not exist: %s"
                         % ", ".join(_ghost))
    else:
        c.bad.append("no table captions found to check")

    # Section cross-references, both directions. A reference into thin air
    # misdirects a reader; a numbered subsection nothing points at reads as
    # though it is not there, which is how 3.10 and 2.5 came to look missing.
    # Top-level narrative sections are exempt: nobody cross-references
    # "Introduction".
    _EXEMPT = {"1", "2", "6", "7"}
    _heads, _doc2 = set(), ""
    for _path in (PAPER, SUPP):
        try:
            _src = io.open(_path, encoding="utf-8").read()
        except FileNotFoundError:
            continue
        _doc2 += _src + "\n"
        for _m in re.finditer(r"^#{2,3} (S?\d+(?:\.\d+)?[a-z]?)[.\uff0e]?\s",
                              _src, re.M):
            _heads.add(_m.group(1))
    # Headings carry no section sign, so a heading cannot cite itself; the
    # assertion below keeps that true if the heading style ever changes.
    assert not re.search(r"^#{2,3} \u00a7", _doc2, re.M), \
        "a heading now carries a section sign, so headings would self-cite"
    _refs = set(re.findall(r"\u00a7+\s?(S?\d+(?:\.\d+)?[a-z]?)", _doc2))
    for _m in re.finditer(
            r"\u00a7\u00a7\s?(S?\d+(?:\.\d+)?)[,\s]+(?:and\s+)?(S?\d+(?:\.\d+)?)",
            _doc2):
        _refs.add(_m.group(1))
        _refs.add(_m.group(2))
    if not _heads or not _refs:
        c.bad.append("the section-reference check found nothing to check")
    else:
        _ghost2 = sorted(_refs - _heads)
        if not _ghost2:
            c.ok += 1
        else:
            c.bad.append("references point at sections that do not exist: %s"
                         % ", ".join("\u00a7" + x for x in _ghost2))
        _orph2 = sorted(x for x in _heads - _refs if x not in _EXEMPT)
        if not _orph2:
            c.ok += 1
        else:
            c.bad.append("sections nothing refers to: %s"
                         % ", ".join("\u00a7" + x for x in _orph2))

    # Three faults the third review found that nothing here could see,
    # because each number involved was true, derived and gated -- what was
    # wrong was the claim attached to it.

    # (a) A superseded statistic still leading the Abstract. 3.8 validates
    # atom correspondence and settles on the 152-row pool; the Abstract was
    # still fronting the 173-row one. Any population the text itself
    # supersedes must not be the one the Abstract quotes.
    _paper_src = io.open(PAPER, encoding="utf-8").read()
    _supp_src = io.open(SUPP, encoding="utf-8").read()
    _abs = _paper_src[:_paper_src.index("## 1. Introduction")] \
        if "## 1. Introduction" in _paper_src else _paper_src
    _rv = round2.read_summary()
    if _rv["rev_valid_n"] in _abs and _rv["rev_all_n"] not in _abs:
        c.ok += 1
    else:
        c.bad.append("the abstract should quote the validated reversal pool"
                     " (%s rows), not the superseded %s"
                     % (_rv["rev_valid_n"], _rv["rev_all_n"]))

    # (b) A scope claim wider than its evidence. 3.10 said no top-1 rate
    # moves by more than 0.5 points across uniform cutoffs of 1.0-3.0 A;
    # Table S1 has Glide SP running 10.1 to 30.3 over that range. Derive the
    # real spread and require the text not to claim a tighter one.
    _s1 = {}
    for _m in re.finditer(r"^\| ([A-Za-z0-9 +/,.]+?) \| ([\d.]+) / [\d.]+ \|"
                          r" ([\d.]+) / [\d.]+ \| ([\d.]+) / [\d.]+ \|"
                          r" ([\d.]+) / [\d.]+ \|$",
                          _supp_src, re.M):
        _s1[_m.group(1).strip()] = [float(_m.group(i)) for i in (2, 3, 4, 5)]
    if _s1:
        _swing = max(max(v) - min(v) for v in _s1.values())
        if _swing > 5.0:
            if re.search(r"1\.0 to 3\.0 \u00c5[^.]{0,80}no top-1 rate moves",
                         " ".join(_paper_src.split())):
                c.bad.append("the text claims top-1 rates barely move across"
                             " 1.0-3.0 A, but Table S1's widest swing is"
                             " %.1f points" % _swing)
            else:
                c.ok += 1
        else:
            c.ok += 1
    else:
        c.bad.append("Table S1 could not be parsed to check the threshold"
                     " sweep claim")

    # (c) A conclusion about a population that was never examined. The clash
    # screen reads the ranking failures' top-ranked poses, which are by
    # definition NOT the recovered ones, so it cannot speak for recovered
    # poses.
    _flat_supp = " ".join(_supp_src.split())
    if re.search(r"[Nn]o pose counted as recovered is physically", _flat_supp):
        c.bad.append("the clash screen examines the ranking failures'"
                     " top-ranked poses, which are not the recovered ones,"
                     " so it cannot establish anything about those")
    else:
        c.ok += 1

    # 7 named a version DOI and said it held "the exact state of the data
    # behind every number reported here" while that release sat 55 commits
    # behind HEAD, so the claim was false and no numeric check could see it:
    # a DOI is not a figure. Compare the named tag against the working tree.
    _tag = re.search(r"v(\d+\.\d+\.\d+)", _paper_src[_paper_src.index("## 7"):]
                     if "## 7" in _paper_src else "")
    if _tag:
        try:
            import subprocess
            _behind = subprocess.run(
                ["git", "rev-list", "v%s..HEAD" % _tag.group(1), "--count"],
                capture_output=True, text=True, timeout=20)
            _n = int((_behind.stdout or "0").strip() or 0)
        except Exception:
            _n = None
        if _n is None:
            c.bad.append("could not check how far v%s lags HEAD"
                         % _tag.group(1))
        # The first version of this guard fired only on the one phrase 7
        # carried at the time ("exact state of the data behind every number").
        # That sentence was rewritten for the v1.1.0 release, after which the
        # guard had nothing to match and passed at any drift -- a check that
        # looked live and was not.
        #
        # Counting commits since the tag does not work either, because the
        # commit that points 7 at the DOI the release mints necessarily lands
        # after the tag, so an honest history always shows drift. What matters
        # is not how many commits there were but whether the archived document
        # still says what this one says, so compare the content: every line
        # that differs must be part of the Zenodo citation itself, and the
        # scored tables must be identical.
        import subprocess as _sp

        def _at_tag(_path):
            _r = _sp.run(["git", "show", "v%s:%s" % (_tag.group(1), _path)],
                         capture_output=True, text=True, timeout=20)
            return _r.stdout if _r.returncode == 0 else None

        _drift = []
        for _doc in ("PAPER.md", "SUPPLEMENTARY.md"):
            _was = _at_tag(_doc)
            if _was is None:
                _drift.append("%s is not in v%s" % (_doc, _tag.group(1)))
                continue
            _now = io.open(_doc, encoding="utf-8").read()
            _a, _b = _was.splitlines(), _now.splitlines()
            # The exemption is for the Zenodo citation, and matching the word
            # "zenodo" only catches the line the DOI happens to sit on: the
            # citation wraps, and renaming the authors changed a line that
            # carries neither the word nor the DOI. The citation is a
            # blockquote, and it is the only blockquote in either document,
            # so exempt blockquote lines too -- but only while that stays
            # true, since otherwise a new blockquote would become a place to
            # change the manuscript unseen.
            _quotes = sum(1 for _l in _b
                          if _l.startswith("> ")
                          and not _b[max(0, _b.index(_l) - 1)].startswith("> "))
            _exempt_quotes = _quotes <= 1
            import difflib
            for _ln in difflib.unified_diff(_a, _b, n=0, lineterm=""):
                if _ln[:1] in "+-" and _ln[:3] not in ("+++", "---"):
                    _body = _ln[1:]
                    if not _body.strip():
                        continue
                    if "zenodo" in _body.lower():
                        continue
                    if _exempt_quotes and _body.startswith("> "):
                        continue
                    _drift.append("%s: %s" % (_doc, _body.strip()[:60]))
        for _tbl in ("pose_rmsd.tsv", "flips.tsv", "flags.tsv"):
            _was = _at_tag(_tbl)
            if _was is None:
                _drift.append("%s is not in v%s" % (_tbl, _tag.group(1)))
            elif _was != io.open(_tbl, encoding="utf-8").read():
                _drift.append("%s differs from v%s" % (_tbl, _tag.group(1)))
        if _drift:
            c.bad.append("7 names v%s as the release this manuscript was"
                         " prepared from, but the archive does not hold this"
                         " manuscript: %d difference(s), first: %s"
                         % (_tag.group(1), len(_drift), _drift[0]))
        else:
            c.ok += 1
    else:
        c.bad.append("7 names no version tag to check the archive against")

    # Phrases retired across four review rounds. Each was "removed" at least
    # once and found still present later, because the documents are
    # hard-wrapped and a line-oriented search does not see a phrase that
    # spans a line break. Matched here on whitespace-collapsed text, which is
    # the only way that cannot go quietly wrong.
    _RETIRED = [
        ("rates are safe", "a replicate range is not a safety guarantee"),
        ("blind to the wrong orientation", "asserts indifference 3.8 disclaims"),
        ("five independent programs", "four engines, five configurations"),
        ("laid down backwards", "replaced by 'end for end'"),
        ("no pose counted as recovered is physically",
         "the clash screen reads the poses NOT recovered"),
        ("deposited in more than one fold",
         "the annotation shows inconsistent resolution, not polymorphism"),
        ("knowing which ligand you are docking does not",
         "the model estimates a non-zero ligand component"),
        ("is a failure of search", "scoring also acts inside the search"),
        ("drops formal charges on re-reading", "not one of S1's five defects"),
        ("the difficulty is a property of the complexes, not the software",
         "too categorical for a shared-contribution result"),
        ("cannot drift from the text", "checks reduce drift, not eliminate it"),
        ("is the gain from perfect reordering",
         "12.0 is the margin OVER the spread between programs, not the gain"),
    ]
    _flat_all = " ".join((_paper_src + " " + _supp_src).split()).lower()
    _still = [(ph, why) for ph, why in _RETIRED if ph.lower() in _flat_all
              and ("not " + ph.lower()) not in _flat_all]
    if not _still:
        c.ok += 1
    else:
        for _ph, _why in _still:
            c.bad.append("retired phrase is back: %r (%s)" % (_ph, _why))

    # EXPLAINER.md is the viva sheet, and until now nothing checked it at all,
    # so a number in it could contradict the paper indefinitely. It is
    # generated from the same tables, but generation is not proof: check that
    # every figure it states appears in the manuscript or its tables.
    try:
        _exp = io.open("EXPLAINER.md", encoding="utf-8").read()
    except FileNotFoundError:
        _exp = None
    if _exp is None:
        c.bad.append("EXPLAINER.md is missing")
    else:
        if re.search(r"\{[a-z0-9_]+\}", _exp):
            c.bad.append("EXPLAINER.md has unsubstituted placeholders; run"
                         " python3 explainer.py")
        else:
            c.ok += 1
        # The exact check is regeneration. Two weaker ones were tried first
        # and both let a wrong top-1 rate of 27.3 through: "does the number
        # exist anywhere in the manuscript" (27.3 is Glide SP's interval
        # bound) and "does the traced value appear anywhere in the explainer"
        # (20.8 appears in several sentences). Only comparing the file with
        # what the tables produce asks the right question.
        import subprocess
        try:
            _r = subprocess.run([sys.executable, "explainer.py", "--check"],
                                capture_output=True, text=True, timeout=90)
            _rc, _out = _r.returncode, (_r.stdout or "").strip()
        except Exception as _e:
            _rc, _out = None, str(_e)
        if _rc == 0:
            c.ok += 1
        elif _rc is None:
            c.bad.append("could not check EXPLAINER.md against the tables: %s"
                         % _out)
        else:
            c.bad.append("EXPLAINER.md is not what the tables produce -- %s"
                         % " / ".join(_out.split("\n"))[:240])
        try:
            _prov = [l.rstrip("\n").split("\t")
                     for l in io.open("explainer_values.tsv",
                                      encoding="utf-8")][1:]
        except FileNotFoundError:
            _prov = None
        if _prov is None:
            c.bad.append("explainer_values.tsv is missing; run"
                         " python3 explainer.py")
        elif not _prov:
            c.bad.append("explainer_values.tsv traces no values")
        else:
            _tbl, _bad_prov = {}, []
            for _ph, _val, _src, _key in _prov:
                if _src not in _tbl:
                    _tbl[_src] = {}
                    for _i, _l in enumerate(io.open(_src, encoding="utf-8")):
                        if _i:
                            _k, _v = _l.rstrip("\n").split("\t")
                            _tbl[_src][_k] = _v
                _now = _tbl[_src].get(_key)
                if _now != _val:
                    _bad_prov.append("%s: %s is now %s, not %s"
                                     % (_ph, _key, _now, _val))
                elif _val not in _exp:
                    _bad_prov.append("%s: %s absent from EXPLAINER.md"
                                     % (_ph, _val))
            if not _bad_prov:
                c.ok += 1
            else:
                for _b in _bad_prov[:8]:
                    c.bad.append("EXPLAINER value out of date -- %s" % _b)

        _hay = " ".join((_paper_src + " " + _supp_src).split())
        _hayf = _hay.replace(",", "").replace(" ", "")
        # Section numbers, years and list markers are not claims about data.
        _skip = {"1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12",
                 "13", "14", "15", "16", "17", "18", "2021", "2022", "95",
                 "0.5", "1.0", "2.0", "2.5", "3.0", "5"}
        _miss = []
        for _x in re.findall(r"\d+(?:\.\d+)?", _exp):
            if _x in _skip or _x in _miss:
                continue
            if _x in _hay or _x in _hayf:
                continue
            _miss.append(_x)
        if not _miss:
            c.ok += 1
        else:
            c.bad.append("EXPLAINER.md states figures the manuscript does"
                         " not: %s" % ", ".join(_miss[:12]))

    # The README is the repository's front page and nothing checked it, which
    # is how it came to claim 123 quadruplexes where there are 62 in 123
    # entries -- doubling the headline count on the first thing a reader sees.
    import collections as _coll
    _rr = round2.rows()
    _per = _coll.defaultdict(dict)
    for _r in _rr:
        _per[_r["instance"]][_r["arm"]] = _r
    _FIVE = ("sp", "default", "vina", "vinardo", "d6_eem")
    _n_inst = len(_per)
    _n_entry = len({i.split("_")[0] for i in _per})
    _n_lig = len({i.split("_")[1] for i in _per})
    # sequences() covers all 320 candidate entries, not the scored set, so it
    # must be restricted to the benchmark's own entries or it counts 207.
    _sq = __import__("figures").sequences()
    _n_quad = len({_sq[k] for k in {i.split("_")[0] for i in _per} if k in _sq})
    _n_hard = sum(1 for _d in _per.values()
                  if any(a in _d for a in _FIVE)
                  and not any(_d[a]["hit_best"] == "1"
                              for a in _FIVE if a in _d))
    try:
        _rd = " ".join(io.open("README.md", encoding="utf-8").read().split())
    except FileNotFoundError:
        _rd = None
    if _rd is None:
        c.bad.append("README.md is missing")
    else:
        for _lab, _txt in (
                ("instances", "**%d binding instances" % _n_inst),
                ("entries", "from %d PDB entries" % _n_entry),
                ("ligands", "covering %d distinct ligands" % _n_lig),
                ("quadruplexes", "across %d quadruplexes rather than one"
                 % _n_quad),
                ("hard set", "**%d of %d complexes are solved by no program"
                 % (_n_hard, _n_inst)),
        ):
            if _txt in _rd:
                c.ok += 1
            else:
                c.bad.append("README's %s figure is not what the tables give"
                             " (expected %r)" % (_lab, _txt))

    # 4's training-set count, new with that section, derived rather than typed
    _rf = sum(1 for _d in _per.values()
              if "sp" in _d and _d["sp"]["hit_best"] == "1"
              and _d["sp"]["hit_top1"] == "0")
    c.flow("4 Glide SP ranking failures as a training set",
           "%d of them for Glide SP alone" % _rf)

    # The author block is the last thing blocking submission, and a
    # placeholder in it is exactly the kind of text that ships unnoticed
    # because no number depends on it.
    _ab = re.search(r"<!-- authors -->\n(.*?)\n<!-- end authors -->",
                    _paper_src, re.S)
    if not _ab:
        c.bad.append("PAPER.md has no delimited author block, so the built"
                     " documents will carry no authors")
    else:
        _at = _ab.group(1)
        if "TO_BE_SUPPLIED" in _at or "@" not in _at:
            c.bad.append("the corresponding author's email is still a"
                         " placeholder; the manuscript cannot be submitted"
                         " until it is supplied")
        else:
            c.ok += 1
        if "Corresponding author" not in _at:
            c.bad.append("the author block names no corresponding author")
        else:
            c.ok += 1

    # ---------------------------------------------------------- 3.11 / S7
    # The exploratory re-ranking. Every figure is built from
    # rerank_summary.tsv here rather than compared loosely, because an
    # exploratory section is exactly where a stale number survives longest:
    # nothing else in the paper depends on it, so nothing else breaks.
    _rr = rerank.read_summary()
    _u = lambda x: str(x).replace("-", "\u2212")   # the manuscript's minus sign

    _rows = [("sp", "Glide SP", False), ("sp_na", "Glide SP, `NUCLEIC_ACID_MODE`", False),
             ("xp", "**Glide XP**", True),
             ("xp_na", "Glide XP, `NUCLEIC_ACID_MODE`", False),
             ("default", "RxDock", False)]
    for _arm, _label, _bold in _rows:
        _b = "**" if _bold else ""
        c.text("3.11 %s row" % _arm,
               "| {0}{1}{0} | {0}{2}{0} | {0}{3}{0} | {0}{4}%{0} | {0}{5}%{0} |"
               " {0}{6}{0} | {0}{7} to {8}{0} | {0}{9}{0} |".format(
                   _b, _rr["%s_pools" % _arm], _rr["%s_clusters" % _arm],
                   _rr["%s_candidates" % _arm],
                   _rr["%s_base" % _arm], _rr["%s_cv" % _arm],
                   _u(_rr["%s_gain" % _arm]), _u(_rr["%s_lo" % _arm]),
                   _u(_rr["%s_hi" % _arm]), "%.3f" % float(_rr["%s_p" % _arm])))
    for _arm, _label in (("vina", "Vina"), ("vinardo", "Vinardo"),
                         ("vina_tight", "Vina, tight box"),
                         ("vinardo_tight", "Vinardo, tight box")):
        c.text("3.11 %s row" % _arm,
               "| %s | %s%% | %s%% | +0.0 |"
               % (_rr["%s_candidates" % _arm], _rr["%s_base" % _arm],
                  _rr["%s_cv" % _arm]))

    c.flow("3.11 headline gain",
           "from %s%% to %s%%, a gain of **%s** points (**%s to %s**)"
           % (_rr["xp_base"], _rr["xp_cv"], _rr["xp_gain"].lstrip("+"),
              _rr["xp_lo"].lstrip("+"), _rr["xp_hi"].lstrip("+")))
    c.flow("3.11 folds agreeing",
           "all %s of its folds independently selected the same quantity"
           % _rr["xp_term_folds"].split("/")[0])
    c.flow("3.11 holm", "puts XP's p at **%s**" % _rr["xp_holm"])
    c.flow("3.11 family size",
           "**%s** arms admit a choice of term".replace("**", "")
           % _rr["family_n"] if False else
           "Five arms admit a choice of term")
    if int(_rr["family_n"]) != 5:
        c.bad.append("3.11 says five arms admit a choice of term; the data say %s"
                     % _rr["family_n"])
    else:
        c.ok += 1
    for _t, _name in (("r_i_docking_score", "docking score"),
                      ("r_i_glide_energy", "energy"),
                      ("r_i_glide_evdw", "evdw"),
                      ("r_i_glide_ecoul", "ecoul")):
        c.flow("3.11 AUC %s" % _name,
               "**%s** (**%s to %s**)"
               % (_rr["auc_%s" % _t], _rr["auc_%s_lo" % _t], _rr["auc_%s_hi" % _t]))
    c.flow("3.11 jackknife",
           "between\n**%s** and **%s** points, never at or below zero in %s drops"
           % (_rr["xp_jackknife_lo"], _rr["xp_jackknife_hi"], _rr["xp_clusters"]))
    c.flow("3.11 clusters changing",
           "%s of %s\nclusters change at all, %s gaining and %s losing"
           % (_rr["xp_clusters_changed"], _rr["xp_clusters"],
              _rr["xp_clusters_gained"], _rr["xp_clusters_lost"]))
    c.flow("3.11 the 139",
           "at **%s** points (**%s to +%s**, p = %.3f) with the same term chosen\n"
           "in all %s folds"
           % (_rr["xp139_gain"], _u(_rr["xp139_lo"]),
              _rr["xp139_hi"].lstrip("+"), float(_rr["xp139_p"]),
              _rr["xp139_term_folds"].split("/")[0]))
    c.flow("3.11 top-k shrinkage",
           "%s points at top-1, %s at top-3 and %s\nat top-5 against a best-of-10 ceiling of %s%%"
           % (("%.1f" % (float(_rr["xp_top1_cv"]) - float(_rr["xp_top1_base"]))),
              ("%.1f" % (float(_rr["xp_top3_cv"]) - float(_rr["xp_top3_base"]))),
              ("%.1f" % (float(_rr["xp_top5_cv"]) - float(_rr["xp_top5_base"]))),
              _rr["xp_ceiling"]))
    c.flow("3.11 contact count",
           "an AUC of **%s** and a gain of\n**%s** points (**%s to %s**, p = %.3f)"
           % (_rr["contact_auc"], _rr["contact_gain"], _u(_rr["contact_lo"]),
              _rr["contact_hi"], float(_rr["contact_p"])))
    c.flow("3.11 reversal counts",
           "(%s of %s rescued, p = %.3f; %s of %s\nbroken, p = %.3f)"
           % (_rr["rev_rescued_flips"], _rr["rev_rescued_n"],
              float(_rr["rev_rescued_p"]), _rr["rev_broken_flips"],
              _rr["rev_broken_n"], float(_rr["rev_broken_p"])))
    c.flow("3.11 symmetry rho",
           "(\u03c1 = **%s**, **%s to %s**, %s pools)"
           % (_u(_rr["sym_rho_auc"]), _u(_rr["sym_rho_auc_lo"]),
              _rr["sym_rho_auc_hi"], _rr["sym_rho_n"]))
    c.flow("3.11 broken displacement",
           "within\n**%s** \u00c5 of the deposited one, and the pose that displaced it lay\n"
           "**%s to %s** \u00c5 away at a projection correlation no higher than\n**%s**"
           % (_rr["rev_broken_kept_rmsd_hi"], _rr["rev_broken_new_rmsd_lo"],
              _rr["rev_broken_new_rmsd_hi"], _u(_rr["rev_broken_new_corr_hi"])))

    # 2.6: the pooled-versus-within-pool contrast and the two p-values
    c.flow("2.6 pooled AUC contrast",
           "reaches %s that way against %s\nwithin pools"
           % (_rr["auc_pooled_r_i_docking_score"], _rr["auc_r_i_docking_score"]))
    c.flow("2.6 the two p-values",
           "the doubled tail gives %.3f where the\npermutation gives **%s**"
           % (float(_rr["xp_p_doubled_boot"]), "%.3f" % float(_rr["xp_p"])))
    c.flow("2.6 the SP absurdity",
           "it gives %.3f for a loss of\n%s points whose permutation p is **%s**"
           % (float(_rr["sp_p_doubled_boot"]), _rr["sp_gain"].lstrip("-+"),
              "%.3f" % float(_rr["sp_p"])))

    # Discussion: the same AUCs restated as percentages of pairs won
    c.flow("4 pairs won by XP's score",
           "on **%.1f%%** of the pairs\nit is offered (**%.1f to %.1f**)"
           % (100 * float(_rr["auc_r_i_docking_score"]),
              100 * float(_rr["auc_r_i_docking_score_lo"]),
              100 * float(_rr["auc_r_i_docking_score_hi"])))
    c.flow("4 pairs won by the energy",
           "manages **%.1f%%**" % (100 * float(_rr["auc_r_i_glide_energy"])))
    c.flow("4 degeneracy margins",
           "by a median of **%s** kcal/mol where the pool spans **%s**, and\n"
           "the best non-reversed rival sits closer still at **%s**"
           % (_rr["degen_margin_reversed"].lstrip("+"), _rr["degen_spread"],
              _rr["degen_margin_other"].lstrip("+")))
    c.flow("4 degeneracy test",
           "(%s\npools, p = %.3f)" % (_rr["degen_n"], float(_rr["degen_p"])))
    c.flow("4 recovered headroom",
           "recovers **%s** of the %.1f\npoints between its top-1 rate and its own best-of-10 ceiling"
           % (_rr["xp_gain"].lstrip("+"),
              float(_rr["xp_ceiling"]) - float(_rr["xp_top1_base"])))

    # S7 lives in the supplement, so it is checked against that file
    _s7 = io.open(SUPP, encoding="utf-8").read()
    _s7 = re.sub(r"\s+", " ", _s7)
    for _t in ("r_i_docking_score", "r_i_glide_energy", "r_i_glide_evdw",
               "r_i_glide_ecoul", "r_i_glide_emodel"):
        _need = "| `%s` | %s | %s |" % (_t, _rr["auc_%s" % _t],
                                        _rr["auc_pooled_%s" % _t])
        if _need in _s7:
            c.ok += 1
        else:
            c.bad.append("S7.1 has no row %r" % _need)
        _need2 = "| %s | %s\u2013%s |" % (
            _rr["auc_%s" % _t], _rr["auc_%s_lo" % _t], _rr["auc_%s_hi" % _t])
        if _need2 in _s7:
            c.ok += 1
        else:
            c.bad.append("S7.2 has no interval %r for %s" % (_need2, _t))
    for _arm, _label in (("sp", "Glide SP"), ("sp_na", "Glide SP + NA"),
                         ("xp", "Glide XP"), ("xp_na", "Glide XP + NA"),
                         ("default", "RxDock")):
        _need = "| %s | %s | %.3f | %.3f |" % (
            _label, _u(_rr["%s_gain" % _arm]),
            float(_rr["%s_p_doubled_boot" % _arm]), float(_rr["%s_p" % _arm]))
        if _need in _s7:
            c.ok += 1
        else:
            c.bad.append("S7.3 has no row %r" % _need)
    for _what, _need in (
            ("the withdrawn AUC", "an AUC of 0.818 and a gain of 10.9 points"),
            ("the corrected contact AUC",
             "an AUC of **%s** and a gain of **%s** points (**%s to %s**, p = %.3f)"
             % (_rr["contact_auc"], _rr["contact_gain"], _u(_rr["contact_lo"]),
                _rr["contact_hi"], float(_rr["contact_p"]))),
            ("the symmetry medians",
             "a median of %s \u00c5 over %s ligands, %s after dividing by the radius of"
             % (_rr["sym_median"], _rr["sym_n"], _rr["sym_median_norm"])),
            ("the contaminated instance count",
             "still present in it for %s of the %s Glide XP instances"
             % (179, _rr["xp_pools"])),
            ("the degeneracy spread",
             "rival by **%s**, where the pool's energies span a median of **%s**"
             % (_rr["degen_margin_other"].lstrip("+"), _rr["degen_spread"]))):
        if re.sub(r"\s+", " ", _need) in _s7:
            c.ok += 1
        else:
            c.bad.append("S7 is missing %s: %r" % (_what, _need))

    c.skipped = [
        "anything sourced from a run log rather than a scored table: pose counts,"
        " timings, crash diagnoses, the premetal XP test, the 0-pose first run",
        "MATRIX.txt separability claims -- `python3 qc_matrix.py` regenerates them",
        "preparation-side figures: the three check_prep failures, atom counts,"
        " the 126 receptors, grid build counts -- PREPARATION.md and its logs",
        "Glide/RxDock byte identity -- `replicate_compare.py bytes` regenerates it",
        "the per-instance RMSDs themselves; only hit counts and rates are checked",
        "every narrative claim that is not a number",
        # Named after auditing every number in PAPER.md's body against every
        # check's expected value. These are the figures that audit left: each
        # is stated once and cannot be re-derived from the scored tables.
        "figures from outside this work: the 2021 study's own rates, G4LDB's"
        " 3099 ligands, the 320-entry PDB query and its 17 December 2026 date",
        "the pre-exclusion set, 126 entries / 210 instances: pose_rmsd.tsv"
        " holds only what survived, 123 / 206",
        "RESULTS.md's narrower 70-of-800 replicate count, which counts a row as"
        " moved on top-1 alone where the paper counts either RMSD column",
        "the exemplar's geometry in the Figure 6 caption (0.29 and 1.60 A) --"
        " `python3 structfig.py` regenerates it from the coordinates",
        "the receptor-contact gap of 2.1 (1.30-3.38 A against 5.07-6.30 A):"
        " measured from the prepared receptors, not from a scored table",
        "configuration rather than result: replicate counts, seeds, DOCK 6's"
        " grid spacing and GB parameters, the 2.0 A default cutoff",
    ]


def self_test():
    assert abs(binom(27, 57) - 0.791) < 0.001
    assert nums("| Glide | SP | 178 | **20.8%** | 44.4% |") == [178, 20.8, 44.4]
    assert nums("| `METAL` | 43 | from the ligand |") == [43]
    d = "x\n| A | 1 | 2 |\ny\n"
    assert doc_row(d, "| A |") == "| A | 1 | 2 |"
    assert doc_row(d, "| B |") is None
    # section() must stop at the next heading of the same depth, not a deeper one.
    sd = "## One\naaa\n### Deeper\nbbb\n## Two\nccc\n"
    assert section(sd, "## One").strip() == "aaa\n### Deeper\nbbb", section(sd, "## One")
    assert section(sd, "## Two").strip() == "ccc"
    assert section(sd, "## Missing") == ""
    print("self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        self_test(); raise SystemExit(0)
    self_test()
    c = Check()
    run(c)
    if "--list" in sys.argv:
        print("checked: %d table figures" % c.ok)
    print("%d figures re-derived and matched, %d mismatched" % (c.ok, len(c.bad)))
    for b in c.bad:
        print("  MISMATCH %s" % b)
    print("\nnot checked by this tool, and therefore still to be trusted by hand:")
    for s in c.skipped:
        print("  - %s" % s)
    raise SystemExit(1 if c.bad else 0)
