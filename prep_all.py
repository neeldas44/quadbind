"""Prepare all 126 entries without opening Maestro.

MAESTRO.md describes this as hand work. Hand work is also unreproducible work:
126 receptors prepared over several sittings cannot be described in a methods
section, and a reviewer cannot repeat them. Everything the Protein Preparation
Wizard and LigPrep do from the GUI they also do from the command line, so the
preparation becomes a script, with the same settings for every entry and a
record of which entries needed something else.

One prepwizard run per entry, not two. The complex is prepared whole -- that is
the only way the ligand gets correct bond orders, because the deposited PDB has
none -- and the receptor is then rebuilt from it by keeping exactly the residues
that dock/receptor/<id>.pdb contains. That file already is the benchmark's
definition of the target, so the prepared receptor matches it by construction
rather than by hope, and check_prep.py can still check.

Settings, and why:
  -noimpref   no restrained minimisation. A pose benchmark compares docked
              coordinates against deposited ones; letting the heavy atoms
              relax first moves the answer key.
  -noepik     on the complex. Ligand ionisation is LigPrep's job below, where
              it can be done at one stated pH and reduced to one state.

Ligands follow section 4: LigPrep, Epik at pH 7.4 +/- 0.0, one state, input
chirality respected (-g, not -ac, which means the opposite of how it reads).
Metal complexes bypass LigPrep entirely and are written straight from the
prepared complex, because neither Epik nor LigPrep can be trusted with a
coordination sphere.

Instances are matched to prepared residues by CENTROID, not by chain and
residue number. Preparation is free to renumber; it is not free to move an atom
when -noimpref is set, so the centroid is the one label that survives. A match
beyond 1 A is refused rather than guessed at.

Run under Schrodinger's python, from the project root:
    $SCHRODINGER/run prep_all.py [--jobs N] [--only 1L1H,2HRI] [--selftest]
"""
import argparse
import csv
import os
import shutil
import subprocess
import sys

S = os.environ.get("SCHRODINGER", r"C:\Program Files\Schrodinger2025-3")
WORK = "prep_work"
REC = os.path.join("prep", "rec")
LIG = os.path.join("prep", "lig")
PH, PHT = "7.4", "0.0"
METALS = {"Ru", "Pt", "Au", "Cu", "Ni", "Ir", "Co", "Pd", "Ag", "Re", "Os",
          "Rh", "Zn", "Mn", "Fe", "V", "Cr"}
MATCH_CUT = 1.0     # A between deposited and prepared ligand centroid


def centroid(pts):
    n = float(len(pts))
    return [sum(p[i] for p in pts) / n for i in range(3)]


def pdb_heavy(path):
    """Heavy atoms of a PDB as (chain, resseq, resname) -> [(x,y,z)]."""
    out = {}
    for l in open(path, encoding="utf-8"):
        if l.startswith("ENDMDL"):
            break
        if not l.startswith(("ATOM", "HETATM")):
            continue
        el = (l[76:78].strip() or l[12:16].strip()[0]).upper()
        if el == "H" or el == "D":
            continue
        key = (l[21], l[22:27].strip(), l[17:20].strip())
        out.setdefault(key, []).append((float(l[30:38]), float(l[38:46]),
                                        float(l[46:54])))
    return out


def dist(a, b):
    return sum((a[i] - b[i]) ** 2 for i in range(3)) ** 0.5


def best_match(target, groups):
    """(key, separation) of the group whose centroid is nearest `target`."""
    best, sep = None, 1e9
    for key, cen in groups.items():
        d = dist(target, cen)
        if d < sep:
            best, sep = key, d
    return best, sep


def selftest():
    assert centroid([(0, 0, 0), (2, 4, 6)]) == [1.0, 2.0, 3.0]
    g = {"a": [0.0, 0.0, 0.0], "b": [10.0, 0.0, 0.0]}
    k, d = best_match([9.5, 0.0, 0.0], g)
    assert k == "b" and abs(d - 0.5) < 1e-9, (k, d)
    # The nearest group is still the nearest when it is far: the caller, not
    # this function, decides that 30 A is not a match.
    k, d = best_match([100.0, 0.0, 0.0], g)
    assert k == "b" and d > MATCH_CUT
    print("self-test OK", file=sys.stderr)


def run(args, log):
    with open(log, "a", encoding="utf-8") as fh:
        fh.write("\n$ " + " ".join(args) + "\n")
        p = subprocess.run(args, stdout=fh, stderr=subprocess.STDOUT, text=True)
    return p.returncode == 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--only", default="")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    selftest()
    if a.selftest:
        return 0
    from entry_prep import prepare_entry      # imported late: needs the API
    rows = [l.rstrip("\n").split("\t")
            for l in open(os.path.join("dock", "instances.tsv"),
                          encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    by = {}
    for r in rows[1:]:
        by.setdefault(r[0], []).append({k: r[i] for k, i in h.items()})
    only = {x for x in a.only.split(",") if x}
    todo = [e for e in sorted(by) if not only or e in only]
    os.makedirs(WORK, exist_ok=True)
    os.makedirs(REC, exist_ok=True)
    os.makedirs(LIG, exist_ok=True)
    results = []
    if a.jobs > 1:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=a.jobs) as ex:
            for res in ex.map(lambda e: prepare_entry(e, by[e]), todo):
                results.append(res)
                print(res["line"]); sys.stdout.flush()
    else:
        for e in todo:
            res = prepare_entry(e, by[e])
            results.append(res)
            print(res["line"]); sys.stdout.flush()
    with open("prep_all.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["pdb_id", "status", "receptor_atoms", "ligands_written",
                    "ligands_expected", "note"])
        for r in results:
            w.writerow([r["pdb_id"], r["status"], r["rec_atoms"],
                        r["written"], r["expected"], r["note"]])
    bad = [r for r in results if r["status"] not in ("ok", "cached")]
    print("\n%d of %d entries prepared, %d with problems"
          % (len(results) - len(bad), len(results), len(bad)))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
