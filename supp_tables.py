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
         ("EXCLUDED", "excluded before scoring (2.1)")]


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
    """Instances no one of the five independent programs recovers at best-of-10.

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
                   % (i, pdb, lig, (t.get("method") or "?").split()[0], f or "none"))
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
                   % (pdb, (t.get("method") or "?").split()[0],
                      res if res else "—", fold,
                      g.get("tetrads") or "—", g.get("cation") or "—",
                      len(per[pdb]), ", ".join(ligs),
                      seqs_of(pdb, tri) or "—"))
    return out, len(per), sum(len(v) for v in per.values())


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
    body.append("Table 6. The remaining five are recorded and reported but are")
    body.append("not part of that split.")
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
    body.append("The **%d instances** that none of the five independent programs"
                % nhard)
    body.append("recovers at best-of-10 (§3.3). An instance a program never")
    body.append("answered counts as unsolved, which is the denominator §3.3")
    body.append("quotes. This is the list the paper refers to as a reusable hard")
    body.append("set; it is given here so that it can be used without rerunning")
    body.append("anything.")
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
    body.append("here.")
    body.append("")
    body.append("**Table S6.** Every entry in the scored benchmark.")
    body.append("")
    body.extend(ct)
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
