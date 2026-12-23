"""Flag ligands whose modelled pose is not a single, well-resolved answer.

A pose benchmark scores a prediction against the deposited coordinates, so it
assumes those coordinates are one unambiguous pose. 7QVQ is not: its gold
complex is modelled over four equally occupied positions, which is the whole
subject of the paper. Rather than special-case one entry, this screens every
ligand on the three things that break that assumption -- partial occupancy,
alternate locations, and poor fit to the density.

RCSB's validation scores carry all three, so no coordinates need downloading.
RSCC and occupancy exist only for diffraction entries; NMR ligands are reported
as `no_validation_data`, which is a statement about the method, not a fault.

Reads triage_checked.tsv. Writes ligand_quality.tsv. Run: python ligand_quality.py
"""
import sys

from triage import post, GRAPHQL

RSCC_MIN = 0.80
OCC_MIN = 0.99

Q = """{entries(entry_ids:[%s]){ rcsb_id
  nonpolymer_entities{ nonpolymer_comp{chem_comp{id}}
    nonpolymer_entity_instances{
      rcsb_nonpolymer_entity_instance_container_identifiers{auth_asym_id}
      rcsb_nonpolymer_instance_validation_score{
        alt_id average_occupancy RSCC RSR completeness
        is_subject_of_investigation intermolecular_clashes}}}}}"""


def flags(scores):
    """What is wrong with this ligand instance, if anything."""
    if not scores:
        return ["no_validation_data"], {}
    # NMR entries come back with a score object whose fields are all empty.
    # Without this they score "ok", which claims a density check that was
    # never done -- 124 of the 264 instances here.
    if not any(s.get("RSCC") is not None or s.get("average_occupancy") is not None
               for s in scores):
        return ["no_validation_data"], scores[0]
    best = scores[0]
    for s in scores:
        if (s.get("RSCC") or 0) > (best.get("RSCC") or 0):
            best = s
    out = []
    if len(scores) > 1 or any(s.get("alt_id") for s in scores):
        out.append("alternate_locations")
    occ = best.get("average_occupancy")
    if occ is not None and occ < OCC_MIN:
        out.append("partial_occupancy")
    rscc = best.get("RSCC")
    if rscc is not None and rscc < RSCC_MIN:
        out.append("weak_density")
    return out or ["ok"], best


def selftest():
    f, _ = flags([])
    assert f == ["no_validation_data"]
    f, b = flags([{"RSCC": 0.95, "average_occupancy": 1.0}])
    assert f == ["ok"] and b["RSCC"] == 0.95
    # An NMR ligand has no density to fit; that is not a clean bill of health.
    f, _ = flags([{"RSCC": None, "average_occupancy": None, "alt_id": None}])
    assert f == ["no_validation_data"], f
    f, _ = flags([{"RSCC": 0.95, "average_occupancy": 0.25}])
    assert f == ["partial_occupancy"], f
    f, _ = flags([{"RSCC": 0.5, "average_occupancy": 1.0}])
    assert f == ["weak_density"], f
    # Two alt locations: the better-fitting one is reported, and the split flagged.
    f, b = flags([{"RSCC": 0.6, "alt_id": "A", "average_occupancy": 0.5},
                  {"RSCC": 0.9, "alt_id": "B", "average_occupancy": 0.5}])
    assert "alternate_locations" in f and b["RSCC"] == 0.9, (f, b)
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    rows = [l.rstrip("\n").split("\t") for l in open("triage_checked.tsv",
                                                     encoding="utf-8")]
    ci = {c: i for i, c in enumerate(rows[0])}
    keep, ids = {}, []
    for r in rows[1:]:
        if r[ci["final"]] != "quadruplex":
            continue
        ids.append(r[ci["pdb_id"]])
        for l in r[ci["ligands"]].split(";"):
            if l:
                keep.setdefault(r[ci["pdb_id"]], set()).add(l.split("|")[0])

    out = []
    for i in range(0, len(ids), 25):
        lit = ",".join('"%s"' % e for e in ids[i:i + 25])
        data = post(GRAPHQL, {"query": Q % lit})
        for e in data["data"]["entries"] or []:
            for ne in e.get("nonpolymer_entities") or []:
                cid = ((ne.get("nonpolymer_comp") or {}).get("chem_comp") or {}).get("id")
                if cid not in keep.get(e["rcsb_id"], ()):
                    continue
                for inst in ne.get("nonpolymer_entity_instances") or []:
                    ident = (inst.get(
                        "rcsb_nonpolymer_entity_instance_container_identifiers") or {})
                    f, best = flags(
                        inst.get("rcsb_nonpolymer_instance_validation_score"))
                    out.append((e["rcsb_id"], cid, ident.get("auth_asym_id", ""),
                                best.get("average_occupancy"), best.get("RSCC"),
                                best.get("RSR"), ";".join(f)))
        print("  %d/%d" % (min(i + 25, len(ids)), len(ids)), file=sys.stderr)

    with open("ligand_quality.tsv", "w", encoding="utf-8") as fh:
        fh.write("pdb_id\tcomp_id\tchain\toccupancy\tRSCC\tRSR\tflags\n")
        for r in sorted(out):
            fh.write("\t".join("" if v is None else str(v) for v in r) + "\n")

    tally = {}
    for r in out:
        for f in r[6].split(";"):
            tally[f] = tally.get(f, 0) + 1
    print("\n=== %d ligand instances ===" % len(out))
    for k, v in sorted(tally.items(), key=lambda kv: -kv[1]):
        print("  %-22s %d" % (k, v))
    bad = sorted({(r[0], r[1], r[6]) for r in out
                  if r[6] not in ("ok", "no_validation_data")})
    print("\nentries with a flagged ligand: %d" % len({b[0] for b in bad}))
    for b in bad:
        print("   %-5s %-6s %s" % b)
    print("\nwrote ligand_quality.tsv")


if __name__ == "__main__":
    main()
