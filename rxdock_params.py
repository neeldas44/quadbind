"""Give RxDock the DNA it is about to be handed.

RxDock's shipped ionic-atom-charges.json assigns the -0.5 phosphate charges by
residue name, and the names it knows are RNA: A, ADE, C, CYT, G, GUA, U, URA,
with the pre-2008 atom names O1P and O2P.

Every receptor in this benchmark is DNA -- DA, DC, DG, DT, DI -- deposited with
the modern OP1 and OP2. Not one of them matches. Left alone, RxDock would dock
cationic ligands into a quadruplex whose backbone carries no formal charge at
all, and the run would finish cleanly and mean nothing. This is the same class
of error as docking without the channel ions, and it is harder to spot.

So the table is extended rather than trusted: deoxy names added, modern atom
names added alongside the old ones, nothing removed.

RxDock appends "data/" to RBT_ROOT, so the copy is written as
dock/rxdock_data/data/... and RBT_ROOT points at dock/rxdock_data. Pointing it
at a directory without a data/ subdirectory makes RxDock read a file that is
not there, hand the empty stream to its JSON parser, and abort with a parse
error that names nothing.

Run inside WSL: RXDOCK_SHARE=<env>/share/rxdock python3 rxdock_params.py
"""
import json
import os
import shutil
import sys

SRC_ENV = "RXDOCK_SHARE"
OUT = os.path.join("dock", "rxdock_data", "data")
TABLE = "ionic-atom-charges.json"
PHOS = {"OP1": -0.5, "OP2": -0.5, "O1P": -0.5, "O2P": -0.5}
# deoxy name -> the RNA section it copies, plus DT and DI which have none
DNA = {"DA": "A", "DC": "C", "DG": "G", "DT": "U", "DI": "G",
       "DU": "U", "THY": "U", "INO": "G"}


def extend(table):
    """Add the deoxy residues and the modern phosphate atom names."""
    secs = list(table.get("sections", []))
    for dna, rna in DNA.items():
        base = dict(table.get(rna, {}))
        base.update(PHOS)
        table[dna] = base
        if dna not in secs:
            secs.append(dna)
    # the RNA sections themselves still carry only O1P/O2P
    for rna in ("A", "ADE", "C", "CYT", "G", "GUA", "U", "URA"):
        if rna in table:
            table[rna].update(PHOS)
    table["sections"] = secs
    return table


def selftest():
    t = extend({"sections": ["G"], "G": {"O1P": -0.5, "O2P": -0.5}})
    assert t["DG"]["OP1"] == -0.5 and t["DG"]["OP2"] == -0.5, t["DG"]
    assert t["DG"]["O1P"] == -0.5, t["DG"]        # old names kept too
    assert t["G"]["OP1"] == -0.5, t["G"]          # RNA sections fixed as well
    assert "DG" in t["sections"] and "G" in t["sections"]
    assert t["DT"]["OP1"] == -0.5                 # DT has no RNA counterpart
    # extending twice must not change the result
    assert extend(dict(t)) == t
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    src = os.environ.get(SRC_ENV)
    if not src or not os.path.isdir(src):
        sys.exit("set %s to the installed share/rxdock directory" % SRC_ENV)
    if os.path.isdir(OUT):
        shutil.rmtree(OUT)
    shutil.copytree(src, OUT)
    p = os.path.join(OUT, TABLE)
    with open(p, encoding="utf-8") as fh:
        table = json.load(fh)
    before = sum(1 for k in table if k.startswith("D"))
    table = extend(table)
    with open(p, "w", encoding="utf-8") as fh:
        json.dump(table, fh, indent=2)
    print("%s: %d deoxy sections before, %d after"
          % (TABLE, before, sum(1 for k in table if k in DNA)), file=sys.stderr)


if __name__ == "__main__":
    main()
