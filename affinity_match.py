"""Match QuadBind ligand chemotypes to measured G-quadruplex binding data.

G4LDB 3.0 (the obvious source) is currently serving its JavaScript bundles as
text/html, so the site cannot boot and has no usable download or API. This uses
ChEMBL's NUCLEIC-ACID quadruplex targets instead, which are smaller but have a
real API and InChIKeys.

Reads triage.tsv. Writes affinity_match.tsv and chembl_g4_activities.tsv.
Run: python affinity_match.py
"""
import json
import os
import sys
import time
import urllib.parse
import urllib.request

from triage import post, GRAPHQL

CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"

# ChEMBL NUCLEIC-ACID targets that are G-quadruplexes, from target/search?q=quadruplex.
G4_TARGETS = [
    "CHEMBL3832742",  # Quadruplex DNA (H. sapiens)
    "CHEMBL5209894",  # Quadruplex DNA
    "CHEMBL6066606",  # Quadruplex RNA
    "CHEMBL4845621",  # c-di-GMP G-quadruplex
    "CHEMBL5169301",  # BLM/c-MYC G4 quadruplex DNA
    "CHEMBL5169302",  # DHX36/c-MYC G4 quadruplex DNA
    "CHEMBL5169303",  # NM23-H2/c-MYC G4 quadruplex DNA
    "CHEMBL6195058",  # NS3/TRF2 G-quadruplex RNA
]


def get(url):
    """GET with exponential backoff.

    Long paged runs against EBI trip transient DNS/connection failures
    (getaddrinfo), which recover within seconds; a few short retries are not
    enough, so back off up to ~2 minutes before giving up.
    """
    delay = 2
    for attempt in range(7):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return json.load(r)
        except Exception as exc:
            if attempt == 6:
                raise
            print("   retry in %ds (%s)" % (delay, exc), file=sys.stderr)
            time.sleep(delay)
            delay = min(delay * 2, 60)


def clean(v):
    """Flatten whitespace: long IUPAC names carry embedded newlines that split rows."""
    return " ".join(str(v).split())


def stereo_key(inchikey):
    """Connectivity plus stereochemistry: the first two InChIKey blocks.

    Doxorubicin and 4'-epidoxorubicin are epimers, so they share a skeleton but
    not this. Matching on the skeleton alone gave both PDB ligands both drugs'
    activities -- 57 pooled values each, half of them the wrong molecule.
    """
    return "-".join(inchikey.split("-")[:2]) if inchikey else ""


def match(inchikey, by_key, by_skel):
    """ChEMBL molecules for a PDB ligand, exact stereochemistry first.

    Falls back to the skeleton only when nothing matches with stereochemistry,
    which is what makes salts and protonation states still match.
    """
    if not inchikey:
        return [], "none"
    hits = sorted(by_key.get(stereo_key(inchikey), ()))
    if hits:
        return hits, "stereo"
    hits = sorted(by_skel.get(skeleton(inchikey), ()))
    return hits, ("skeleton" if hits else "none")


def skeleton(inchikey):
    """First InChIKey block: the connectivity layer.

    Matching on it ignores stereochemistry, protonation and salt form, which
    routinely differ between a deposited PDB ligand and the compound as assayed.
    """
    return inchikey.split("-")[0] if inchikey else ""


# Heavy enough to pass the MW filter, but not quadruplex ligands: helicase
# cofactors, the thrombin active-site inhibitor PPACK that rides along in every
# thrombin-aptamer structure, free nucleotides, and one long PEG.
# Dropping these is what separates "a small molecule is bound somewhere in the
# asymmetric unit" from "a small molecule binds the quadruplex".
# Checked against the coordinates by contacts.py: every component here that was
# called a protein cofactor is confirmed, 48 instances with no exception. DGP,
# DCM, PCG, 4BW and P5R do touch the nucleic acid -- they are excluded because
# they are nucleotides and a PEG, not because they sit elsewhere.
NONCOGNATE = {
    "ADP", "ATP", "AGS",   # helicase/replisome nucleotide cofactors
    "SF4",                 # iron-sulfur cluster (FANCJ)
    "0G6",                 # PPACK, covalent thrombin active-site inhibitor
    "DGP", "DCM", "PCG",   # free mononucleotides
    "4BW",                 # cyclic GMP-AMP, riboswitch cognate not a G4 drug
    "IHP",                 # inositol hexakisphosphate, protein-site ligand
    "P5R", "PEG", "PG4",   # polyethylene glycols, crystallisation additives
    "GOL", "MPD",          # glycerol and MPD, cryoprotectants
    "SPM", "SPK",          # spermine; binds the grooves, but it is in the drop
                           # to get crystals, not to be a drug
    "EPE",                 # HEPES, buffer
    "THM",                 # thymidine, a bare nucleoside
    "NCO",                 # cobalt hexammine, a K+ surrogate rather than a ligand
}


def chemotypes_from_triage(path=None, drop_noncognate=True):
    """Entries and their ligand chemotypes, minus the non-cognate ligands.

    An entry whose only ligands are non-cognate has nothing to score, so it
    leaves the affinity set; it stays in the triage table for the pose benchmark.

    Prefers triage_checked.tsv, where review_check.py has replaced the sequence
    guess with ONQUADRO's tetrad annotation, and falls back to the raw triage.
    """
    if path is None:
        path = ("triage_checked.tsv" if os.path.exists("triage_checked.tsv")
                else "triage.tsv")
    keep, ids = set(), {}
    with open(path, encoding="utf-8") as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        ci = {c: i for i, c in enumerate(cols)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if "final" in ci:
                if f[ci["final"]] != "quadruplex":
                    continue
            elif not f[ci["verdict"]].startswith(("include", "review")):
                continue
            pdb = f[ci["pdb_id"]]
            cognate = False
            for lig in f[ci["ligands"]].split(";"):
                if not lig:
                    continue
                cid = lig.split("|")[0]
                if drop_noncognate and cid in NONCOGNATE:
                    continue
                cognate = True
                ids.setdefault(cid, set()).add(pdb)
            if cognate or not drop_noncognate:
                keep.add(pdb)
    return keep, ids


CC_QUERY = """{chem_comps(comp_ids:[%s]){
  rcsb_id chem_comp{name formula_weight} rcsb_chem_comp_descriptor{InChIKey SMILES}}}"""


def pdb_descriptors(comp_ids):
    out = {}
    ids = sorted(comp_ids)
    for i in range(0, len(ids), 50):
        lit = ",".join('"%s"' % c for c in ids[i:i + 50])
        data = post(GRAPHQL, {"query": CC_QUERY % lit})
        for cc in data["data"]["chem_comps"] or []:
            d = cc.get("rcsb_chem_comp_descriptor") or {}
            out[cc["rcsb_id"]] = {
                "name": (cc.get("chem_comp") or {}).get("name", ""),
                "mw": (cc.get("chem_comp") or {}).get("formula_weight"),
                "inchikey": d.get("InChIKey") or "",
                "smiles": d.get("SMILES") or "",
            }
    return out


def quadruplex_assays():
    """Assay IDs whose description mentions a quadruplex.

    Most G4 assays are filed under generic targets such as CHEMBL345 ('Nucleic
    Acid'), not the eight quadruplex-named targets, so searching by target alone
    misses the bulk of the data. The server-side search is fuzzy, hence the
    literal re-check on the description.
    """
    ids = set()
    url = "%s/assay/search.json?q=quadruplex&limit=1000" % CHEMBL
    while url:
        data = get(url)
        for a in data.get("assays", []):
            if "quadruplex" in (a.get("description") or "").lower():
                ids.add(a["assay_chembl_id"])
        nxt = (data.get("page_meta") or {}).get("next")
        url = ("https://www.ebi.ac.uk" + nxt) if nxt else None
        print("   assays matched: %d" % len(ids), file=sys.stderr)
    return sorted(ids)


def _collect(url, rows, label):
    while url:
        data = get(url)
        for a in data.get("activities", []):
            rows.append({
                "target": a.get("target_chembl_id") or label,
                "molecule": a.get("molecule_chembl_id") or "",
                "type": a.get("standard_type") or "",
                "value": a.get("standard_value"),
                "units": a.get("standard_units") or "",
                "assay": a.get("assay_description") or "",
            })
        nxt = (data.get("page_meta") or {}).get("next")
        url = ("https://www.ebi.ac.uk" + nxt) if nxt else None


def chembl_activities():
    """Activities from the G4 targets AND from every quadruplex-described assay."""
    rows = []
    for tid in G4_TARGETS:
        _collect("%s/activity.json?target_chembl_id=%s&limit=1000" % (CHEMBL, tid),
                 rows, tid)
    print("  by target: %d activities" % len(rows), file=sys.stderr)

    assays = quadruplex_assays()
    print("  quadruplex-described assays: %d" % len(assays), file=sys.stderr)
    for i in range(0, len(assays), 40):
        chunk = ",".join(assays[i:i + 40])
        _collect("%s/activity.json?assay_chembl_id__in=%s&limit=1000"
                 % (CHEMBL, urllib.parse.quote(chunk)), rows, "assay")
        print("   activities %d (assays %d/%d)"
              % (len(rows), min(i + 40, len(assays)), len(assays)), file=sys.stderr)

    seen, uniq = set(), []
    for r in rows:  # the two routes overlap
        k = (r["molecule"], r["assay"][:120], r["type"], r["value"])
        if k not in seen:
            seen.add(k)
            uniq.append(r)
    return uniq


def chembl_inchikeys(mol_ids):
    out = {}
    ids = sorted(m for m in mol_ids if m)
    for i in range(0, len(ids), 50):
        chunk = ids[i:i + 50]
        url = ("%s/molecule.json?molecule_chembl_id__in=%s&limit=50"
               % (CHEMBL, urllib.parse.quote(",".join(chunk))))
        data = get(url)
        for m in data.get("molecules", []):
            props = m.get("molecule_structures") or {}
            out[m["molecule_chembl_id"]] = props.get("standard_inchi_key") or ""
        print("   inchikeys %d/%d" % (min(i + 50, len(ids)), len(ids)), file=sys.stderr)
    return out


def selftest():
    assert skeleton("STQGQHZAVUOBTE-VGBVRHCVSA-N") == "STQGQHZAVUOBTE"
    assert skeleton("") == ""
    # Daunomycin and doxorubicin differ by one OH: skeletons must NOT collide.
    assert skeleton("STQGQHZAVUOBTE-VGBVRHCVSA-N") != skeleton("AOJJSUZBOXZQNB-TZSSRYMLSA-N")
    # Same compound, different stereo/salt suffix: skeletons MUST collide.
    assert skeleton("REFJWTPEDVJJIY-UHFFFAOYSA-N") == skeleton("REFJWTPEDVJJIY-XYZZYABCSA-M")
    # 5O6B is Pif1 helicase + ADP only: no cognate ligand, so it must leave the
    # affinity set. 7X2Z (pyridostatin 7U0) must stay.
    ent, chem = chemotypes_from_triage()
    assert "ADP" not in chem and "0G6" not in chem
    assert "5O6B" not in ent, "entry whose only ligand is a cofactor must drop"
    # Epimers must not share a ChEMBL record. DM2 is doxorubicin, DM6 epirubicin.
    dox, epi = "AOJJSUZBOXZQNB-TZSSRYMLSA-N", "AOJJSUZBOXZQNB-VTZDEGQISA-O"
    bk = {"AOJJSUZBOXZQNB-TZSSRYMLSA": {"CHEMBL53463"},
          "AOJJSUZBOXZQNB-VTZDEGQISA": {"CHEMBL417"}}
    bs = {"AOJJSUZBOXZQNB": {"CHEMBL53463", "CHEMBL417"}}
    assert match(dox, bk, bs) == (["CHEMBL53463"], "stereo")
    assert match(epi, bk, bs) == (["CHEMBL417"], "stereo")
    # A salt form has no stereo entry of its own, so it must still fall back.
    assert match("AOJJSUZBOXZQNB-QQQQQQQQSA-M", bk, bs)[1] == "skeleton"
    assert "7X2Z" in ent and "7U0" in chem
    allent, allchem = chemotypes_from_triage(drop_noncognate=False)
    assert "ADP" in allchem and len(allent) > len(ent)
    # The structurally confirmed set must never readmit a non-quadruplex.
    assert "9I16" not in ent and "9I16" not in allent, "RecQL duplex must stay out"
    assert "6KXZ" in ent, "hand-confirmed tetramolecular G4 must stay in"
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    entries, chemo = chemotypes_from_triage()
    print("carried-forward entries: %d, chemotypes: %d" % (len(entries), len(chemo)),
          file=sys.stderr)

    print("fetching PDB descriptors...", file=sys.stderr)
    desc = pdb_descriptors(chemo)

    print("fetching ChEMBL G4 activities...", file=sys.stderr)
    acts = chembl_activities()
    mols = {a["molecule"] for a in acts}
    print("activities: %d over %d molecules" % (len(acts), len(mols)), file=sys.stderr)

    print("fetching ChEMBL InChIKeys...", file=sys.stderr)
    keys = chembl_inchikeys(mols)

    by_skel, by_key = {}, {}
    for mol, ik in keys.items():
        if ik:
            by_skel.setdefault(skeleton(ik), set()).add(mol)
            by_key.setdefault(stereo_key(ik), set()).add(mol)

    acts_by_mol = {}
    for a in acts:
        acts_by_mol.setdefault(a["molecule"], []).append(a)

    with open("chembl_g4_activities.tsv", "w", encoding="utf-8") as fh:
        fh.write("molecule\tinchikey\ttarget\ttype\tvalue\tunits\tassay\n")
        for a in acts:
            fh.write("\t".join(clean(x) for x in [
                a["molecule"], keys.get(a["molecule"], ""), a["target"], a["type"],
                a["value"] or "", a["units"], a["assay"][:200]]) + "\n")

    matched = 0
    with open("affinity_match.tsv", "w", encoding="utf-8") as fh:
        fh.write("comp_id\tname\tmw\tinchikey\tn_pdb_entries\tpdb_entries\t"
                 "chembl_ids\tn_activities\tactivity_types\tmatch_level\n")
        for cid in sorted(chemo):
            d = desc.get(cid, {})
            ik = d.get("inchikey", "")
            hits, level = match(ik, by_key, by_skel)
            acts_here = [a for m in hits for a in acts_by_mol.get(m, [])]
            if hits:
                matched += 1
            types = sorted({a["type"] for a in acts_here if a["type"]})
            fh.write("\t".join(clean(x) for x in [
                cid, d.get("name", ""), d.get("mw") or "", d.get("inchikey", ""),
                len(chemo[cid]), ";".join(sorted(chemo[cid])),
                ";".join(hits), len(acts_here), ";".join(types), level]) + "\n")

    covered = {p for cid in chemo
               if match(desc.get(cid, {}).get("inchikey", ""), by_key, by_skel)[0]
               for p in chemo[cid]}
    print("\n=== affinity match ===")
    print("chemotypes with ChEMBL G4 data : %d / %d" % (matched, len(chemo)))
    print("PDB entries thereby covered    : %d / %d" % (len(covered), len(entries)))
    print("\nwrote affinity_match.tsv, chembl_g4_activities.tsv")


if __name__ == "__main__":
    main()
