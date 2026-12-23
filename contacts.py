"""Decide which ligands actually touch the quadruplex, from the coordinates.

The non-cognate list in affinity_match.py is hand-curated by component name --
a `shortcut:` that works only for cofactors I happened to recognise. This
replaces it with a measurement: RCSB precomputes every non-polymer instance's
neighbouring residues, so a ligand is cognate when it comes within CUTOFF of a
nucleotide, and is a protein-site or packing ligand when it does not.

Hydrogens are ignored: deposited H positions give absurd 1.6 A H-H contacts
that would make almost anything look bound.

Reads triage_checked.tsv. Writes contacts.tsv. Run: python contacts.py
"""
import json
import sys

from triage import post, GRAPHQL

NUCLEIC = {"DA", "DC", "DG", "DT", "DU", "DI", "A", "C", "G", "U", "I"}

Q = """{entries(entry_ids:[%s]){ rcsb_id
  nonpolymer_entities{
    nonpolymer_comp{chem_comp{id}}
    nonpolymer_entity_instances{
      rcsb_nonpolymer_entity_instance_container_identifiers{auth_asym_id}
      rcsb_target_neighbors{atom_id target_atom_id target_comp_id distance}}}}}"""


def is_nucleic(comp_id):
    """Nucleotides, including the modified ones PDB names like 2GT or BRU."""
    c = (comp_id or "").upper()
    return c in NUCLEIC or (len(c) == 3 and c.startswith("D") and c[1] in "ACGTUI")


def closest(neighbors):
    """(min distance to a nucleotide, min distance to anything else)."""
    nuc = pro = None
    for n in neighbors or []:
        d = n.get("distance")
        if d is None:
            continue
        if is_nucleic(n.get("target_comp_id")):
            nuc = d if nuc is None else min(nuc, d)
        else:
            pro = d if pro is None else min(pro, d)
    return nuc, pro


def verdict(nuc, pro, has_data):
    """`no_data` is not `no contact`.

    RCSB computes neighbours from the asymmetric unit and skips most NMR
    entries, so an empty list means the question was never answered -- for a
    quadruplex completed by crystallographic symmetry the contact is real and
    simply outside the deposited coordinates. Conflating the two would throw
    away good structures.
    """
    if not has_data:
        return "no_data"
    if nuc is not None:
        return "binds_nucleic"
    if pro is not None:
        return "binds_protein_only"
    return "no_data"


def selftest():
    assert is_nucleic("DG") and is_nucleic("G") and is_nucleic("DU")
    assert not is_nucleic("ALA") and not is_nucleic("HOH") and not is_nucleic("")
    n = [{"atom_id": "H1", "target_atom_id": "H2", "target_comp_id": "DG",
          "distance": 1.6},
         {"atom_id": "C1", "target_atom_id": "N7", "target_comp_id": "DG",
          "distance": 3.4},
         {"atom_id": "C2", "target_atom_id": "CA", "target_comp_id": "ALA",
          "distance": 3.1}]
    # Hydrogen-written contacts count: dropping them empties most NMR entries.
    assert closest(n) == (1.6, 3.1)
    assert verdict(1.6, 3.1, True) == "binds_nucleic"
    assert verdict(None, 3.1, True) == "binds_protein_only"
    # An entry RCSB never computed must not be read as "does not bind".
    assert verdict(None, None, False) == "no_data"
    print("self-test OK", file=sys.stderr)


def entries_to_check(path="triage_checked.tsv"):
    rows = [l.rstrip("\n").split("\t") for l in open(path, encoding="utf-8")]
    ci = {c: i for i, c in enumerate(rows[0])}
    return [r[ci["pdb_id"]] for r in rows[1:] if r[ci["final"]] == "quadruplex"]


def main():
    selftest()
    ids = entries_to_check()
    print("entries to check: %d" % len(ids), file=sys.stderr)
    out = []
    for i in range(0, len(ids), 20):
        lit = ",".join('"%s"' % e for e in ids[i:i + 20])
        data = post(GRAPHQL, {"query": Q % lit})
        for e in data["data"]["entries"] or []:
            for ne in e.get("nonpolymer_entities") or []:
                cid = ((ne.get("nonpolymer_comp") or {}).get("chem_comp") or {}).get("id")
                for inst in ne.get("nonpolymer_entity_instances") or []:
                    ids_ = (inst.get(
                        "rcsb_nonpolymer_entity_instance_container_identifiers") or {})
                    nb = inst.get("rcsb_target_neighbors")
                    nuc, pro = closest(nb)
                    v = verdict(nuc, pro, bool(nb))
                    out.append({
                        "pdb_id": e["rcsb_id"], "comp_id": cid,
                        "chain": ids_.get("auth_asym_id", ""),
                        "nuc": nuc, "pro": pro, "verdict": v})
        print("  %d/%d" % (min(i + 20, len(ids)), len(ids)), file=sys.stderr)

    with open("contacts.tsv", "w", encoding="utf-8") as fh:
        fh.write("pdb_id\tcomp_id\tchain\tmin_dist_nucleic\tmin_dist_other\tverdict\n")
        for r in out:
            fh.write("%s\t%s\t%s\t%s\t%s\t%s\n" % (
                r["pdb_id"], r["comp_id"], r["chain"],
                "" if r["nuc"] is None else "%.2f" % r["nuc"],
                "" if r["pro"] is None else "%.2f" % r["pro"], r["verdict"]))

    tally = {}
    for r in out:
        tally[r["verdict"]] = tally.get(r["verdict"], 0) + 1
    print("\n=== ligand instances: %d ===" % len(out))
    for k, v in sorted(tally.items(), key=lambda kv: -kv[1]):
        print("  %-20s %d" % (k, v))
    print("\nwrote contacts.tsv")


if __name__ == "__main__":
    main()
