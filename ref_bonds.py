"""Write the answer key again, this time with bonds.

dock/ref/<instance>.pdb is the deposited pose and will stay the definition of
a correct answer, but a PDB carries no bond orders, and RMSD between two
molecules has to know which atom is which. obrms and every other symmetry-
aware comparison needs a real chemical structure on both sides.

So the reference is rebuilt from prep_work/<entry>/<entry>_cx.mae -- the
prepared complex, whose heavy atoms are still at deposited coordinates because
preparation ran with -noimpref -- using the same atom-level match the ligands
were extracted with. This is NOT prep/lig/: those went through LigPrep, which
is free to move atoms, and a reference that moved is not a reference.

Needs prep_all.py to have run. Costs no prepwizard and no LigPrep.
Run: $SCHRODINGER/run ref_bonds.py
"""
import os
import sys

from schrodinger import structure

import prep_all as P
import entry_prep as E

OUT = os.path.join("prep", "ref")


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = [l.rstrip("\n").split("\t")
            for l in open(os.path.join("dock", "instances.tsv"),
                          encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    by = {}
    for r in rows[1:]:
        by.setdefault(r[0], []).append({k: r[i] for k, i in h.items()})
    wrote = skipped = moved = 0
    for entry in sorted(by):
        cx = os.path.join(P.WORK, entry, entry + "_cx.mae")
        if not os.path.exists(cx):
            skipped += len(by[entry])
            continue
        st = E._read_first(cx)
        if st is None:
            skipped += len(by[entry])
            continue
        taken = set()
        for inst in by[entry]:
            dep = P.pdb_heavy(os.path.join("dock", "ref", inst["ref_file"]))
            pts = [p for ps in dep.values() for p in ps]
            idx, miss = E._match_atoms(st, pts, taken)
            if miss > len(pts) // 10:
                skipped += 1
                continue
            taken.update(idx)
            lig = st.extract(idx)
            name = inst["ref_file"][:-4]
            lig.write(os.path.join(OUT, name + ".sdf"))
            # The reference must sit on the deposited pose. If it does not,
            # every RMSD computed against it is wrong by that much and nothing
            # downstream would notice.
            got = P.centroid([(a.x, a.y, a.z) for a in lig.atom
                              if a.element != "H"])
            if P.dist(got, P.centroid(pts)) > 0.1:
                moved += 1
                print("MOVED %s" % name, file=sys.stderr)
            wrote += 1
    print("%d references written, %d skipped, %d off the deposited pose"
          % (wrote, skipped, moved))
    return 1 if moved else 0


if __name__ == "__main__":
    sys.exit(main())
