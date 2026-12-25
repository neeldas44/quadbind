"""Derive the per-instance flags the results are reported by.

Written because two exclusions this project decided on were never carried out:
the six entries with no channel cation (MAESTRO.md section 1a) and the two
covalent entries (section 7). Keeping them in the set is a decision, taken on
25 December; reporting them inside an undifferentiated average is not. This
file is what makes "reported apart" something the numbers can actually do.

Flags are DERIVED from the inputs wherever a derivation exists, so they cannot
drift from what was docked. Only the four that encode a judgement about the
literature -- covalent, ambiguous reference, assembly needed, multiple
positions -- are listed by hand, each cited to the section that decided it.

    python3 flags.py            write flags.tsv
    python3 flags.py --check    verify against the counts the documents state

Note METAL is read off the prepared ligand's own element list, not off the
batch column: 2MCC, 2MCO and 7QVQ are metal complexes filed under 4-special,
so the batch column would have missed six instances.

shortcut: an instance carries a flag or it does not, with no severity. If the
paper needs to rank them, add a column rather than reordering these.
"""
import csv, os, sys

import frame_audit

INSTANCES, EXCLUDED, OUT = "dock/instances.tsv", "excluded.tsv", "flags.tsv"
LIG = "prep/lig"

METALS = {"Ru","Pt","Au","Ir","Ni","Cu","Co","Pd","Rh","Fe","Zn","Mn","Ag","Os","Re","Tb","Eu"}

# Judgements, not derivations. Each cites what decided it.
BY_HAND = {
    "COVALENT":        (["8GP7", "8IJC"],                   "MAESTRO.md section 7"),
    "AMBIGUOUS_REF":   (["7CPS", "6KXZ", "6KN4", "7CSK"],   "MAESTRO.md section 7, anthracyclines"),
    "ASSEMBLY_NEEDED": (["3CCO", "3TVB"],                   "MAESTRO.md section 7"),
    "MULTI_POSITION":  (["7QVQ"],                           "MAESTRO.md section 7, 4 x 0.25 occupancy"),
}

# What the documents say these should come to. A surprise here means the set
# changed under us, which is exactly what this check exists to catch.
EXPECT = {"NO_CHANNEL_ION": 14, "COVALENT": 2, "EXCLUDED": 4, "OVERSIZE": 21,
          "SPECIAL": 25, "WEAK_CONTACT": 4}

# A deposited pose further than this from its receptor is not in contact with
# it. Across the set the closest heavy-atom distance is 1.30-3.38 A for 206
# instances and 5.07-6.30 A for four, with NOTHING in between, so the cut sits
# in an empty 1.6 A gap and no instance is near it. The four are 3CCO_NII_A3
# and 3TVB_DM1_A10/B11/B12 -- both entries already carry ASSEMBLY_NEEDED by
# hand, so this derivation independently corroborates that judgement from the
# coordinates. All nine scored arms miss all four: 0 hits in 36 rows, mean
# best-of-10 7.62 A against 3.85 A for the rest. They are kept in the set and
# reported apart (26 December).
CONTACT_CUT_A = 5.0


def elements(path):
    """Element symbols in a V3000 ligand, from its atom block."""
    out, inblock = set(), False
    with open(path) as fh:
        for line in fh:
            if "BEGIN ATOM" in line:
                inblock = True
            elif "END ATOM" in line:
                break
            elif inblock:
                f = line.split()
                if len(f) > 3:
                    out.add(f[3])
    return out


def derive():
    global CONTACTS
    CONTACTS = frame_audit.contact_distances()
    rows = list(csv.DictReader(open(INSTANCES), delimiter="\t"))
    excluded = {r["instance"] for r in csv.DictReader(open(EXCLUDED), delimiter="\t")}
    byhand = {f: set(p) for f, (p, _) in BY_HAND.items()}
    flags = []
    for r in rows:
        inst, pdb = r["ref_file"][:-4], r["pdb_id"]
        add = flags.append
        if r["ions_deposited"] == "0" and r["ions_placed"] == "0":
            add((inst, "NO_CHANNEL_ION", "no cation in the channel, deposited or placed"))
        sdf = os.path.join(LIG, inst + ".sdf")
        if os.path.exists(sdf):
            m = sorted(elements(sdf) & METALS)
            if m:
                add((inst, "METAL", "contains " + ",".join(m)))
        if r["batch"] == "2-oversize":
            add((inst, "OVERSIZE", "span %s A" % r["lig_span_A"]))
        if r["batch"] == "4-special":
            add((inst, "SPECIAL", "needed a decision before preparation"))
        d = CONTACTS.get(inst)
        if d is not None and d > CONTACT_CUT_A:
            add((inst, "WEAK_CONTACT",
                 "deposited pose is %.2f A from the receptor, not in contact" % d))
        if r["rmsd_cut_A"] != "2.0":
            add((inst, "RAISED_CUT", "hit cut %s A, the reference's own spread" % r["rmsd_cut_A"]))
        if inst in excluded:
            add((inst, "EXCLUDED", "dropped at scoring, see excluded.tsv"))
        for f, pdbs in byhand.items():
            if pdb in pdbs:
                add((inst, f, BY_HAND[f][1]))
    return rows, sorted(flags)


def main():
    rows, flags = derive()
    counts = {}
    for _, f, _ in flags:
        counts[f] = counts.get(f, 0) + 1

    # Self-test: the derivation agrees with what the documents claim, every
    # instance resolved to a real ligand file, and nothing is flagged twice.
    assert len(rows) == 210, len(rows)
    assert len(flags) == len(set(flags)), "duplicate flag rows"
    bad = {k: (counts.get(k, 0), v) for k, v in EXPECT.items() if counts.get(k, 0) != v}
    missing = [r["ref_file"][:-4] for r in rows
               if not os.path.exists(os.path.join(LIG, r["ref_file"][:-4] + ".sdf"))]
    if missing:
        print("MISSING LIGANDS: %d, e.g. %s" % (len(missing), missing[:3]), file=sys.stderr)

    if "--check" in sys.argv:
        for f in sorted(counts):
            print("%-16s %3d instances" % (f, counts[f]))
        if bad:
            for k, (got, want) in bad.items():
                print("MISMATCH %s: derived %d, documents say %d" % (k, got, want), file=sys.stderr)
            return 1
        if missing:
            return 1
        print("\nall %d flag rows derived; counts agree with the documents" % len(flags))
        return 0

    assert not bad, bad
    with open(OUT, "w", newline="\n") as fh:
        fh.write("instance\tflag\tdetail\n")
        for row in flags:
            fh.write("\t".join(row) + "\n")
    print("wrote %s: %d rows over %d instances" % (OUT, len(flags), len({i for i, _, _ in flags})))
    for f in sorted(counts):
        print("  %-16s %3d" % (f, counts[f]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
