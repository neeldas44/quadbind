"""One audit over the whole project, so a mistake has to survive every test.

Each check exists because something went wrong at least once: a ligand
attributed to the wrong isomer, a citation the PDB had wrong, a value entered
against an entry that had already been dropped, a table row shifted by one.

Run: python check.py
"""
import os
import re
import sys

PROBLEMS = []


def fail(check, detail):
    PROBLEMS.append((check, detail))


def table(path, expect=None):
    rows = [l.rstrip("\n").split("\t") for l in open(path, encoding="utf-8")
            if l.strip()]
    if expect and len(rows[0]) != expect:
        fail("shape", "%s header has %d columns, expected %d"
             % (path, len(rows[0]), expect))
    for i, r in enumerate(rows[1:], 2):
        if len(r) != len(rows[0]):
            fail("shape", "%s line %d has %d fields, header has %d"
                 % (path, i, len(r), len(rows[0])))
    return rows[0], rows[1:]


def col(head, rows, name):
    i = head.index(name)
    return [r[i] for r in rows]


def check_all():
    ahead, arows = table("affinities.tsv", 17)
    thead, trows = table("triage_checked.tsv")
    nhead, nrows = table("no_affinity.tsv", 5)
    ti = {c: i for i, c in enumerate(thead)}
    ai = {c: i for i, c in enumerate(ahead)}

    confirmed = {r[ti["pdb_id"]] for r in trows if r[ti["final"]] == "quadruplex"}
    ligands = {}
    for r in trows:
        for l in r[ti["ligands"]].split(";"):
            if l:
                ligands.setdefault(r[ti["pdb_id"]], set()).add(l.split("|")[0])

    # 1. Every value belongs to an entry that survived structural validation.
    for r in arows:
        p = r[ai["pdb_id"]]
        if p not in confirmed:
            fail("entry", "%s carries a value but is not a confirmed quadruplex" % p)

    # 2. Every value is attributed to a ligand that entry actually contains.
    #    This is the check that would have caught L1-cispt standing in for
    #    L1-transpt on 8IJC.
    for r in arows:
        p, c = r[ai["pdb_id"]], r[ai["comp_id"]]
        if p in ligands and c not in ligands[p]:
            fail("ligand", "%s has no ligand %s (it has %s)"
                 % (p, c, ", ".join(sorted(ligands[p]))))

    # 3. Every source is the entry's own citation, not a neighbouring paper's.
    if os.path.exists("citations.tsv"):
        chead, crows = table("citations.tsv")
        cidx = {c: i for i, c in enumerate(chead)}
        pm = {r[cidx["pdb_id"]]: r[cidx["pubmed"]] for r in crows}
        for r in arows:
            p, s = r[ai["pdb_id"]], r[ai["source_pmid"]]
            if s and p in pm and pm[p] and s != pm[p]:
                fail("citation", "%s cites PMID %s, its entry record says %s"
                     % (p, s, pm[p]))

    # 4. A value and "no value reported" cannot both be true of one ligand.
    nid = {(r[0], r[1]) for r in nrows}
    for r in arows:
        k = (r[ai["pdb_id"]], r[ai["comp_id"]])
        if k in nid:
            fail("conflict", "%s/%s is in both affinities.tsv and no_affinity.tsv" % k)

    # 5. Units must be ones normalise.py can read, or the row is dead weight.
    known = {"M-1", "uM-1", "mM-1", "nM-1", "M", "mM", "uM", "nM", "pM", "C",
             "log(M-1)", ""}
    for r in arows:
        if r[ai["unit"]] not in known:
            fail("unit", "%s has unrecognised unit %r"
                 % (r[ai["pdb_id"]], r[ai["unit"]]))

    # 6. A number with no source cannot be rechecked by anyone.
    for r in arows:
        if not r[ai["source_pmid"]].strip():
            fail("source", "%s/%s has no source PMID"
                 % (r[ai["pdb_id"]], r[ai["comp_id"]]))
        if not r[ai["source_locator"]].strip():
            fail("source", "%s/%s has no locator inside the paper"
                 % (r[ai["pdb_id"]], r[ai["comp_id"]]))

    # 7. The same measurement entered twice would double-weight it.
    seen = {}
    for r in arows:
        k = (r[ai["pdb_id"]], r[ai["comp_id"]], r[ai["assay"]], r[ai["value"]],
             r[ai["cation"]], r[ai["pH"]])
        if k in seen:
            fail("duplicate", "%s/%s %s=%s repeated"
                 % (k[0], k[1], k[2], k[3]))
        seen[k] = True

    # 8. Confidence is a controlled vocabulary; a typo silently hides a caveat.
    for r in arows:
        if r[ai["confidence"]] not in ("high", "medium", "low"):
            fail("confidence", "%s has confidence %r"
                 % (r[ai["pdb_id"]], r[ai["confidence"]]))

    # 9. Anything flagged in the notes must not also claim high confidence
    #    without saying why.
    for r in arows:
        note = r[ai["notes"]]
        if r[ai["confidence"]] == "high" and re.search(
                r"\b(DO NOT POOL|NOT INDEPENDENT|VALUES NOT|unknown)\b", note):
            fail("confidence", "%s is marked high but its note warns: %s"
                 % (r[ai["pdb_id"]], note[:60]))

    # 10. A free-text field holding a stray tab or newline would shift columns.
    for i, r in enumerate(arows, 2):
        for f in r:
            if "\r" in f or "\n" in f:
                fail("shape", "affinities.tsv line %d has an embedded newline" % i)

    return len(arows), len({r[0] for r in arows}), len(nrows)


def selftest():
    before = len(PROBLEMS)
    fail("x", "y")
    assert len(PROBLEMS) == before + 1
    PROBLEMS.pop()
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    nrow, nent, nno = check_all()
    print("affinities.tsv : %d rows over %d entries" % (nrow, nent))
    print("no_affinity.tsv: %d ligands with no reported value" % nno)
    if not PROBLEMS:
        print("\nall %d checks passed" % 10)
        return 0
    print("\n%d problems:" % len(PROBLEMS))
    for c, d in PROBLEMS:
        print("  [%s] %s" % (c, d))
    return 1


if __name__ == "__main__":
    sys.exit(main())
