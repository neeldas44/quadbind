"""Record, and later verify, every file a docking run reads.

Why this exists: the headline table is only reproducible if the inputs are
the ones it was produced from, and nothing in the pipeline checked that. The
EL9 amendment was guarded by an ad-hoc before/after hash of prep/lig alone;
the grids, receptors and references had no guard at all. A re-preparation
between two replicates would change Glide's output for a reason that is not
sampling, and the diff would be read as noise.

    python freeze_inputs.py --write    once, when the inputs are final
    python freeze_inputs.py            verify; exit 1 and name what moved

shortcut: hashes file contents only, not the Schrodinger version that made
them; add the build number to the header line if the suite is ever upgraded
mid-study.
"""
import hashlib, os, sys

TREES = ["prep/lig", "prep/rec", "prep/ref", "glide/grid", "dock/rxdock"]
FILES = ["dock/instances.tsv", "ligand_charges.tsv", "excluded.tsv"]
MANIFEST = "inputs.sha256"
SKIP = (".premetal", ".prestrip", ".bak")


def walk():
    for t in TREES:
        for root, _, names in os.walk(t):
            for n in sorted(names):
                if n.endswith(SKIP):
                    continue
                yield os.path.join(root, n).replace("\\", "/")
    for f in FILES:
        if os.path.exists(f):
            yield f


def digest(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def selftest():
    # The manifest must be order-stable, or every verify reports spurious
    # moves. Two walks of the same tree must agree exactly.
    a = list(walk())
    b = list(walk())
    assert a == b, "walk order is not stable"
    assert a, "walk found nothing -- wrong working directory?"
    print("self-test OK: %d input files, stable order" % len(a), file=sys.stderr)


def main():
    selftest()
    write = "--write" in sys.argv
    now = {p: digest(p) for p in walk()}
    if write:
        with open(MANIFEST, "w", encoding="utf-8", newline="\n") as fh:
            for p in sorted(now):
                fh.write("%s  %s\n" % (now[p], p))
        print("wrote %s: %d files" % (MANIFEST, len(now)))
        return 0
    if not os.path.exists(MANIFEST):
        print("no %s -- run --write first" % MANIFEST, file=sys.stderr)
        return 1
    was = {}
    for line in open(MANIFEST, encoding="utf-8"):
        d, _, p = line.rstrip("\n").partition("  ")
        was[p] = d
    changed = sorted(p for p in set(was) & set(now) if was[p] != now[p])
    gone = sorted(set(was) - set(now))
    added = sorted(set(now) - set(was))
    for label, items in (("CHANGED", changed), ("MISSING", gone), ("ADDED", added)):
        for p in items[:20]:
            print("%s %s" % (label, p))
        if len(items) > 20:
            print("%s ... and %d more" % (label, len(items) - 20))
    if changed or gone or added:
        print("inputs do NOT match %s" % MANIFEST)
        return 1
    print("inputs match %s: %d files unchanged" % (MANIFEST, len(now)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
