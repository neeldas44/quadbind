"""Confirm every triaged entry really contains a quadruplex, using ONQUADRO.

triage.py classified entries from their deposited sequence, which is a guess:
it cannot see whether tetrads actually form, and it undercounts quadruplexes
completed by crystallographic symmetry. ONQUADRO detects tetrads in the
biological assembly, so it settles both questions at once -- this replaces the
sequence heuristic flagged as `shortcut:` in triage.py.

Its API is not documented; /api/Quadruplex/GetStructures?query=null returns the
whole list, which is what the site's own Structures page calls.

Writes triage_checked.tsv (triage.tsv plus `onquadro` and `final` columns) and
onq_structures.json. Run: python review_check.py
"""
import json
import os
import sys
import urllib.request

API = ("https://onquadro.cs.put.poznan.pl/api/Quadruplex/GetStructures?query=null")
CACHE = "onq_structures.json"

# Decided by reading the deposition titles and sequences of the entries ONQUADRO
# does not list. Ten are genuinely not quadruplexes; one is a miss on its side.
MANUAL = {
    "6KXZ": ("keep", "parallel tetramolecular G4, TTAGGGT x4 with epirubicin; "
                     "solution NMR entry that ONQUADRO does not list"),
    "4I7Y": ("drop", "thrombin with the HD22 duplex/quadruplex aptamer; no tetrad"),
    "4O3M": ("drop", "BLM helicase with ordinary duplex DNA"),
    "5DAC": ("drop", "Rad50 with a poly(G):poly(C) duplex -- G-tracts but no tetrad"),
    "5O6B": ("drop", "Pif1 with short G-rich ssDNA, unfolded"),
    "5O6E": ("drop", "Pif1 with short G-rich ssDNA, unfolded"),
    "9E2Y": ("drop", "CMG helicase stalled at G4 DNA; no tetrad resolved in this state"),
    "9EJA": ("drop", "FANCJ on fork DNA, closed state; the G4 complex is 9EJ9"),
    "9EJB": ("drop", "FANCJ on fork DNA, open state; the G4 complex is 9EJ9"),
    "9HZG": ("drop", "Ku70/80 with WRN-exo on duplex DNA"),
    "9I16": ("drop", "RecQL with duplex DNA"),
}


def onquadro_ids():
    if not os.path.exists(CACHE):
        with urllib.request.urlopen(API, timeout=180) as r:
            open(CACHE, "wb").write(r.read())
    data = json.load(open(CACHE, encoding="utf-8"))
    return {r["pdbId"].upper() for r in data}


def final_verdict(pdb_id, verdict, in_onq):
    """What the entry is once ONQUADRO has spoken.

    An `include_candidate` that ONQUADRO confirms needs no review; a `review_*`
    that it confirms is a quadruplex and stops being a question.
    """
    if pdb_id in MANUAL:
        keep, _ = MANUAL[pdb_id]
        return "quadruplex" if keep == "keep" else "not_quadruplex"
    if verdict.startswith("exclude"):
        return "excluded_earlier"
    return "quadruplex" if in_onq else "not_quadruplex"


def selftest():
    # ONQUADRO's word decides a review entry either way.
    assert final_verdict("1XYZ", "review_multimolecular", True) == "quadruplex"
    assert final_verdict("1XYZ", "review_has_protein", False) == "not_quadruplex"
    # A hand-checked entry overrides ONQUADRO's silence.
    assert final_verdict("6KXZ", "review_multimolecular", False) == "quadruplex"
    assert final_verdict("9I16", "review_has_protein", False) == "not_quadruplex"
    assert final_verdict("1K2L", "exclude_no_g_tracts", False) == "excluded_earlier"
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    ids = onquadro_ids()
    print("ONQUADRO lists %d PDB entries with a quadruplex" % len(ids), file=sys.stderr)

    rows = [l.rstrip("\n").split("\t") for l in open("triage.tsv", encoding="utf-8")]
    cols = rows[0]
    ci = {c: i for i, c in enumerate(cols)}
    tally = {}
    with open("triage_checked.tsv", "w", encoding="utf-8") as fh:
        fh.write("\t".join(cols + ["onquadro", "final", "note"]) + "\n")
        for r in rows[1:]:
            pdb = r[ci["pdb_id"]].upper()
            in_onq = pdb in ids
            fin = final_verdict(pdb, r[ci["verdict"]], in_onq)
            note = MANUAL.get(pdb, ("", ""))[1]
            fh.write("\t".join(r + ["yes" if in_onq else "no", fin, note]) + "\n")
            tally.setdefault((r[ci["verdict"]], fin), 0)
            tally[(r[ci["verdict"]], fin)] += 1

    print("\n=== triage vs ONQUADRO ===")
    for (v, f), n in sorted(tally.items()):
        print("  %-28s -> %-16s %3d" % (v, f, n))
    print("\nwrote triage_checked.tsv")


if __name__ == "__main__":
    main()
