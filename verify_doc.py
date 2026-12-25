"""Check every per-pass count printed in RESULTS.md against the tables.

Written because two of the eight triples in that table were typed from memory
and were wrong -- 55,55,54 for a run that is 55,54,54. A figure in a document
that nothing re-derives is a figure that drifts.
"""
import csv, re, io
PASSES = ["replicates/pose_rmsd.rep1.tsv", "replicates/pose_rmsd.rep2.tsv",
          "replicates/pose_rmsd.rep3.tsv"]
ARMS = {"Vina": "vina", "Vinardo": "vinardo",
        "Vina, tight": "vina_tight", "Vinardo, tight": "vinardo_tight"}

def counts(path, arm, col):
    n = h = 0
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter="\t"):
        if r["arm"] == arm:
            n += 1
            h += r[col] == "1"
    return h

doc = io.open("RESULTS.md", encoding="utf-8").read()
bad = 0
for label, arm in ARMS.items():
    want_t1 = [counts(p, arm, "hit_top1") for p in PASSES]
    want_bn = [counts(p, arm, "hit_best") for p in PASSES]
    row = re.search(r"^\| %s \| ([\d, ]+) \|[^|]*\| ([\d, ]+) \|" % re.escape(label),
                    doc, re.M)
    if not row:
        print("  %-16s row not found in RESULTS.md" % label); bad += 1; continue
    got_t1 = [int(x) for x in row.group(1).split(",")]
    got_bn = [int(x) for x in row.group(2).split(",")]
    ok = got_t1 == want_t1 and got_bn == want_bn
    print("  %-16s top-1 %s %s  best %s %s  %s"
          % (label, got_t1, "" if got_t1 == want_t1 else "!= %s" % want_t1,
             got_bn, "" if got_bn == want_bn else "!= %s" % want_bn,
             "ok" if ok else "WRONG"))
    bad += not ok
print("%d row(s) wrong" % bad)
raise SystemExit(1 if bad else 0)
