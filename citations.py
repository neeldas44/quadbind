"""Build the manual affinity-extraction worklist.

Every PDB structure paper reports binding data for its own ligand, so the primary
citations are the affinity source of last resort -- and, since G4LDB is down and
ChEMBL covers only a minority of these chemotypes, the main one.

Papers are ranked by how many still-unmeasured chemotypes each one would settle,
so the first papers read remove the most remaining work.

Reads triage.tsv and (if present) affinity_match.tsv. Writes citations.tsv and
extraction_worklist.tsv. Run: python citations.py
"""
import os
import sys

from triage import post, GRAPHQL
from affinity_match import chemotypes_from_triage, clean

# PDB primary citations are occasionally wrong: a group that deposits several
# structures around the same time can have one entry pointed at a sibling paper.
# Each override here was confirmed by matching the entry's depositors, ligand and
# sequence against the replacement paper.
CITATION_FIX = {
    # 7QVQ is Tel24 with a gold(III) TPymT complex (I6K); the PDB lists the
    # group's berberine paper (PMID 36430540), which deposited 8AAD and 7ZUR and
    # never mentions a gold complex. Depositors Bazzicalupi, Ryde, Bergmann and
    # Gratteri are all authors of the paper below, whose abstract describes this
    # exact sequence and ligand.
    "7QVQ": {
        "title": "Computationally enhanced X-ray diffraction analysis of a "
                 "gold(III) complex interacting with the human telomeric DNA "
                 "G-quadruplex. Unravelling non-unique ligand positioning.",
        "journal": "Int J Biol Macromol",
        "year": "2022",
        "pubmed": "35561865",
        "doi": "10.1016/j.ijbiomac.2022.05.033",
    },
}

CIT_QUERY = """{entries(entry_ids:[%s]){
  rcsb_id
  rcsb_primary_citation{title journal_abbrev year
                        pdbx_database_id_PubMed pdbx_database_id_DOI}
}}"""


def citations(entry_ids):
    out = {}
    ids = sorted(entry_ids)
    for i in range(0, len(ids), 60):
        lit = ",".join('"%s"' % e for e in ids[i:i + 60])
        data = post(GRAPHQL, {"query": CIT_QUERY % lit})
        for e in data["data"]["entries"] or []:
            c = e.get("rcsb_primary_citation") or {}
            out[e["rcsb_id"]] = {
                "title": c.get("title") or "",
                "journal": c.get("journal_abbrev") or "",
                "year": c.get("year") or "",
                "pubmed": c.get("pdbx_database_id_PubMed") or "",
                "doi": c.get("pdbx_database_id_DOI") or "",
            }
        print("  citations %d/%d" % (min(i + 60, len(ids)), len(ids)), file=sys.stderr)
    out.update({k: v for k, v in CITATION_FIX.items() if k in out})
    return out


def already_measured(path="affinity_match.tsv"):
    """Chemotypes that ChEMBL already covers, so they need no manual reading."""
    if not os.path.exists(path):
        return set()
    done = set()
    with open(path, encoding="utf-8") as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        ci = {c: i for i, c in enumerate(cols)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(cols) and f[ci["chembl_ids"]]:
                done.add(f[ci["comp_id"]])
    return done


def selftest():
    # An override must replace the wrong citation, and only for that entry.
    got = dict({"7QVQ": {"pubmed": "36430540"}, "8AAD": {"pubmed": "36430540"}})
    got.update({k: v for k, v in CITATION_FIX.items() if k in got})
    assert got["7QVQ"]["pubmed"] == "35561865"
    assert got["8AAD"]["pubmed"] == "36430540"
    # A paper is only worth reading for chemotypes that are still unmeasured.
    covered = {"BER"}
    assert {c for c in ("BER", "QUL") if c not in covered} == {"QUL"}
    assert clean("a\nb\tc") == "a b c"
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    entries, chemo = chemotypes_from_triage()
    covered = already_measured()
    print("entries=%d chemotypes=%d already in ChEMBL=%d"
          % (len(entries), len(chemo), len(covered)), file=sys.stderr)

    cits = citations(entries)

    # entry -> its chemotypes
    by_entry = {}
    for cid, pdbs in chemo.items():
        for p in pdbs:
            by_entry.setdefault(p, set()).add(cid)

    with open("citations.tsv", "w", encoding="utf-8") as fh:
        fh.write("pdb_id\tpubmed\tdoi\tyear\tjournal\tchemotypes\tn_unmeasured\ttitle\n")
        for p in sorted(entries):
            c = cits.get(p, {})
            ligs = sorted(by_entry.get(p, ()))
            unmeasured = [l for l in ligs if l not in covered]
            fh.write("\t".join(clean(x) for x in [
                p, c.get("pubmed", ""), c.get("doi", ""), c.get("year", ""),
                c.get("journal", ""), ";".join(ligs), len(unmeasured),
                c.get("title", "")]) + "\n")

    # One paper often covers several entries; group so each is read once.
    papers = {}
    for p in entries:
        c = cits.get(p, {})
        key = c.get("doi") or c.get("pubmed") or "NO_CITATION:" + p
        rec = papers.setdefault(key, {"entries": set(), "chemo": set(),
                                      "pubmed": c.get("pubmed", ""),
                                      "doi": c.get("doi", ""),
                                      "year": c.get("year", ""),
                                      "journal": c.get("journal", ""),
                                      "title": c.get("title", "")})
        rec["entries"].add(p)
        rec["chemo"] |= by_entry.get(p, set())

    rows = []
    for key, r in papers.items():
        todo = sorted(c for c in r["chemo"] if c not in covered)
        rows.append((len(todo), len(r["entries"]), key, r, todo))
    rows.sort(key=lambda t: (-t[0], -t[1], t[2]))

    with open("extraction_worklist.tsv", "w", encoding="utf-8") as fh:
        fh.write("rank\tn_unmeasured\tn_entries\tpubmed\tdoi\tyear\tjournal"
                 "\tchemotypes_to_extract\tentries\ttitle\n")
        rank = 0
        for n_todo, n_ent, _key, r, todo in rows:
            if not n_todo:
                continue
            rank += 1
            fh.write("\t".join(clean(x) for x in [
                rank, n_todo, n_ent, r["pubmed"], r["doi"], r["year"], r["journal"],
                ";".join(todo), ";".join(sorted(r["entries"])), r["title"]]) + "\n")

    no_cit = [p for p in entries if not (cits.get(p, {}).get("doi")
                                         or cits.get(p, {}).get("pubmed"))]
    need = sum(1 for n, _, _, _, _ in rows if n)
    print("\n=== extraction worklist ===")
    print("unique primary papers        : %d" % len(papers))
    print("papers needing extraction    : %d" % need)
    print("chemotypes still unmeasured  : %d / %d" % (len(chemo) - len(covered), len(chemo)))
    print("entries with no citation     : %d %s" % (len(no_cit), no_cit[:6]))
    if rows and rows[0][0]:
        print("\ntop papers by chemotypes settled:")
        for n_todo, n_ent, _k, r, todo in rows[:8]:
            if n_todo:
                print("  %2d chemotypes, %d entries  %s %s"
                      % (n_todo, n_ent, r["pubmed"] or r["doi"], clean(r["title"])[:58]))
    print("\nwrote citations.tsv, extraction_worklist.tsv")


if __name__ == "__main__":
    main()
