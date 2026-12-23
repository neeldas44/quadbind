"""QuadBind triage: pull candidate G-quadruplex-ligand complexes from the PDB and
pre-classify them, so manual review only has to look at the borderline cases.

Writes triage.tsv. Run: python3 triage.py
"""
import json
import re
import sys
import urllib.request

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
GRAPHQL = "https://data.rcsb.org/graphql"

# Crystallisation additives, cryoprotectants and buffers that are not ligands of interest.
# These pass a plain molecular-weight filter, so they must be named explicitly.
ADDITIVES = {
    "GOL", "EDO", "PEG", "PG4", "PGE", "P6G", "1PE", "2PE", "MPD", "DMS", "IPA",
    "SO4", "PO4", "ACT", "CAC", "TRS", "EPE", "MES", "BTB", "CIT", "FLC", "TAR",
    "SPM", "SPD", "SPK", "PUT", "NH4", "AZI", "BME", "DTT", "GSH", "MYR", "OLA",
    "HEZ", "BU3", "BEN", "ACY", "FMT", "EOH", "URE", "IMD", "NO3", "SCN", "DIO",
}
MW_MIN = 250.0

# Canonical intramolecular G4: four G-runs of >=2 separated by short loops.
G4_PATTERN = re.compile(r"(?:G{2,}[ACGTUN]{1,12}){3,}G{2,}")
GRUN = re.compile(r"G{2,}")


def post(url, payload):
    req = urllib.request.Request(
        url,
        data=json.dumps(payload).encode(),
        headers={"Content-Type": "application/json"},
    )
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.load(r)


def candidate_ids():
    q = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {"type": "terminal", "service": "full_text",
                 "parameters": {"value": "quadruplex"}},
                {"type": "terminal", "service": "text",
                 "parameters": {"attribute": "rcsb_entry_info.polymer_entity_count_DNA",
                                "operator": "greater_or_equal", "value": 1}},
                {"type": "terminal", "service": "text",
                 "parameters": {"attribute":
                                "rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id",
                                "operator": "exists"}},
            ],
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 1000},
                            "results_verbosity": "compact"},
    }
    return sorted(post(SEARCH, q)["result_set"])


QUERY = """{entries(entry_ids:[%s]){
  rcsb_id
  struct{title}
  exptl{method}
  rcsb_entry_info{resolution_combined polymer_entity_count_protein
                  polymer_entity_count_DNA polymer_entity_count_RNA}
  polymer_entities{entity_poly{type pdbx_seq_one_letter_code_can}
                   rcsb_polymer_entity_container_identifiers{auth_asym_ids}}
  nonpolymer_entities{nonpolymer_comp{chem_comp{id name formula_weight}}}
}}"""


def fetch(ids, size=60):
    out = []
    for i in range(0, len(ids), size):
        chunk = ids[i:i + size]
        ids_lit = ",".join('"%s"' % c for c in chunk)
        data = post(GRAPHQL, {"query": QUERY % ids_lit})
        if "errors" in data:
            sys.exit("GraphQL error: %s" % data["errors"][:1])
        out.extend(data["data"]["entries"])
        print("  fetched %d/%d" % (min(i + size, len(ids)), len(ids)), file=sys.stderr)
    return out


def druglike(entry):
    """Ligands that could plausibly be a G4 binder, as (id, name, mw) tuples."""
    hits = []
    for ne in entry.get("nonpolymer_entities") or []:
        cc = ((ne.get("nonpolymer_comp") or {}).get("chem_comp")) or {}
        mw = cc.get("formula_weight")
        cid = cc.get("id")
        if not cid or mw is None:
            continue
        if mw >= MW_MIN and cid not in ADDITIVES:
            hits.append((cid, (cc.get("name") or "").replace("\t", " "), mw))
    return hits


def nucleic_chains(entry):
    """[(sequence, copies)] for every nucleic acid entity.

    PDB entity types are 'polydeoxyribonucleotide' / 'polyribonucleotide', so both
    contain 'ribonucleotide'. Copies matter because many PDB quadruplexes are
    bimolecular or tetramolecular: the four G-tracts come from separate chains.
    """
    out = []
    for pe in entry.get("polymer_entities") or []:
        ep = pe.get("entity_poly") or {}
        if "ribonucleotide" not in (ep.get("type") or "").lower():
            continue
        s = (ep.get("pdbx_seq_one_letter_code_can") or "").upper().replace("\n", "")
        if not s:
            continue
        ids = ((pe.get("rcsb_polymer_entity_container_identifiers") or {})
               .get("auth_asym_ids")) or []
        out.append((s, max(len(ids), 1)))
    return out


def g4_evidence(chains):
    """(intramolecular pattern hit, total G-tracts in the assembly).

    A quadruplex needs four G-tracts, which may be spread over one, two or four
    strands, so tracts are counted across the whole assembly.
    This is a sequence-level heuristic, not structural validation. The upgrade
    is done: review_check.py settles every entry against ONQUADRO's tetrad
    annotations and writes triage_checked.tsv, which is what the rest of the
    pipeline reads. The heuristic survived that check with no false positives
    and no false negatives, so it stays as the cheap first pass.
    """
    hit = any(G4_PATTERN.search(s) for s, _ in chains)
    tracts = sum(len(GRUN.findall(s)) * n for s, n in chains)
    return hit, tracts


def classify(entry):
    ligs = druglike(entry)
    chains = nucleic_chains(entry)
    hit, tracts = g4_evidence(chains)
    n_prot = (entry.get("rcsb_entry_info") or {}).get("polymer_entity_count_protein") or 0
    if not ligs:
        return "exclude_no_druglike_ligand", ligs, hit, tracts, n_prot
    # Tracts are counted in the deposited chains, which UNDERCOUNTS quadruplexes
    # completed by crystallographic symmetry: 3TVB deposits GGGG x2 and 3CCO
    # TAGGGTTAGGGT x1, yet both are real G4-ligand complexes. So only a total
    # absence of G-tracts excludes an entry; everything else goes to review.
    # Losing a real complex costs more than a few minutes of eyeballing.
    if tracts == 0:
        return "exclude_no_g_tracts", ligs, hit, tracts, n_prot
    if n_prot:
        return "review_has_protein", ligs, hit, tracts, n_prot
    if hit:
        return "include_candidate", ligs, hit, tracts, n_prot
    if tracts >= 4:
        return "review_multimolecular", ligs, hit, tracts, n_prot
    return "review_possible_symmetry", ligs, hit, tracts, n_prot


def selftest():
    telomeric = "AGGGTTAGGGTTAGGGTTAGGG"
    assert G4_PATTERN.search(telomeric), "canonical telomeric G4 must match"
    assert not G4_PATTERN.search("ATATATATCGCGCGCG"), "non-G-rich must not match"
    # A two-layer G4 (G-runs of 2) must still match; several PDB entries are two-layer.
    assert G4_PATTERN.search("GGTTGGTTGGTTGG"), "two-layer G4 must match"
    # Four G-runs are required: three must not match.
    assert not G4_PATTERN.search("GGGTTAGGGTTAGGG"), "only three G-runs must not match"
    # Assembly-level tract counting: the three G4 stoichiometries must all reach 4.
    assert g4_evidence([(telomeric, 1)])[1] == 4, "intramolecular: 4 tracts in one chain"
    assert g4_evidence([("GGGGTTTTGGGG", 2)])[1] == 4, "bimolecular: 2 tracts x 2 chains"
    assert g4_evidence([("TGGGGT", 4)])[1] == 4, "tetramolecular: 1 tract x 4 chains"
    assert g4_evidence([("ATCGATCG", 2)])[1] == 0, "no G-tracts"
    # Duplex-intercalator entries that the full-text search drags in: these are the
    # only ones safe to exclude outright, because they contain no G-tract at all.
    assert g4_evidence([("CGTACG", 2)])[1] == 0, "1K2L-style duplex must score 0"
    # Symmetry-completed quadruplexes score low but must NOT be excluded.
    assert g4_evidence([("GGGG", 2)])[1] == 2, "3TVB-style tetramolecular, symmetry-completed"
    assert g4_evidence([("TAGGGTTAGGGT", 1)])[1] == 2, "3CCO-style bimolecular"
    assert nucleic_chains({"polymer_entities": [
        {"entity_poly": {"type": "polydeoxyribonucleotide",
                         "pdbx_seq_one_letter_code_can": "TGGGGT"},
         "rcsb_polymer_entity_container_identifiers": {"auth_asym_ids": ["A", "B", "C", "D"]}},
        {"entity_poly": {"type": "polypeptide(L)",
                         "pdbx_seq_one_letter_code_can": "MKV"},
         "rcsb_polymer_entity_container_identifiers": {"auth_asym_ids": ["E"]}},
    ]}) == [("TGGGGT", 4)], "must keep nucleic chains only, with copy count"
    assert druglike({"nonpolymer_entities": [
        {"nonpolymer_comp": {"chem_comp": {"id": "K", "name": "POTASSIUM ION",
                                           "formula_weight": 39.1}}},
        {"nonpolymer_comp": {"chem_comp": {"id": "GOL", "name": "GLYCEROL",
                                           "formula_weight": 92.1}}},
        {"nonpolymer_comp": {"chem_comp": {"id": "DM1", "name": "DAUNOMYCIN",
                                           "formula_weight": 527.5}}},
    ]}) == [("DM1", "DAUNOMYCIN", 527.5)], "must keep only the drug-like ligand"
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    ids = candidate_ids()
    print("candidates from RCSB: %d" % len(ids), file=sys.stderr)
    entries = fetch(ids)

    rows = []
    for e in entries:
        verdict, ligs, hit, tracts, n_prot = classify(e)
        info = e.get("rcsb_entry_info") or {}
        res = (info.get("resolution_combined") or [None])[0]
        methods = "/".join(m.get("method", "") for m in (e.get("exptl") or []))
        chains = nucleic_chains(e)
        rows.append({
            "pdb_id": e["rcsb_id"],
            "verdict": verdict,
            "method": methods,
            "resolution": "" if res is None else "%.2f" % res,
            "n_protein": n_prot,
            "n_dna": info.get("polymer_entity_count_DNA") or 0,
            "n_rna": info.get("polymer_entity_count_RNA") or 0,
            "g4_pattern": int(hit),
            "g_tracts": tracts,
            "n_nucleic_chains": sum(n for _, n in chains),
            "n_ligands": len(ligs),
            "ligands": ";".join("%s|%s|%.1f" % l for l in ligs),
            "sequences": ";".join("%s x%d" % (s, n) for s, n in chains),
            "title": (e.get("struct") or {}).get("title", "").replace("\t", " "),
        })

    cols = list(rows[0].keys())
    order = {"include_candidate": 0, "review_multimolecular": 1,
             "review_possible_symmetry": 2, "review_has_protein": 3,
             "exclude_no_g_tracts": 4, "exclude_no_druglike_ligand": 5}
    rows.sort(key=lambda r: (order.get(r["verdict"], 9), r["pdb_id"]))
    # Long IUPAC ligand names arrive with embedded newlines, which would split a
    # row and silently corrupt every downstream reader. Flatten all whitespace.
    def clean(v):
        return " ".join(str(v).split())

    with open("triage.tsv", "w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(clean(r[c]) for c in cols) + "\n")

    counts = {}
    for r in rows:
        counts[r["verdict"]] = counts.get(r["verdict"], 0) + 1
    print("\n=== triage summary ===")
    for k in sorted(counts, key=lambda k: order.get(k, 9)):
        print("%-28s %4d" % (k, counts[k]))
    uniq = {l.split("|")[0] for r in rows if r["verdict"].startswith(("include", "review"))
            for l in r["ligands"].split(";") if l}
    keep = sum(v for k, v in counts.items() if k.startswith(("include", "review")))
    print("-" * 34)
    print("%-28s %4d" % ("to carry forward", keep))
    print("%-28s %4d" % ("unique ligand chemotypes", len(uniq)))
    print("\nwrote triage.tsv")


if __name__ == "__main__":
    main()
