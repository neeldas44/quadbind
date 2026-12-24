"""Compare scored replicates of the same docking, and the pose files behind them.

The benchmark publishes success rates to a tenth of a percent. That is only
honest if re-running the same command reproduces them, and for Smina it does
not: the same command, same seed, same single CPU, run alone, returns two
different answers on 3NZ7_SNS_A17 (see MASTERLOG.md, 25 December). This is
what measures the spread instead of assuming it away.

    python3 replicate_compare.py scores a.tsv b.tsv [c.tsv]   per-arm drift and flips
    python3 replicate_compare.py bytes  DIR_A DIR_B           are the pose files identical
    python3 replicate_compare.py --self-test

With three tables, each instance is also classified: 3/3 identical, 2/1 split,
or three distinct answers. Two replicates can only count differences; three
can say whether an instance is bistable or genuinely unstable, which is the
difference between quoting a range and quoting nothing.

Byte mode works because Glide zeroes the gzip mtime field in .sdfgz, so
compressed bytes are directly comparable between runs; Smina writes plain SDF.

shortcut: hits are compared on the flags already in the table, so a change to
the hit rule means re-scoring, not re-running this.
"""
import csv, hashlib, os, statistics, sys

KEY = ("instance", "arm")
NUM = ("top1_rmsd", "best_rmsd")


def load(path):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[tuple(r[k] for k in KEY)] = r
    if not out:
        sys.exit("%s: no rows" % path)
    return out


def num(r, k):
    """RMSD as a float; inf and empty are not comparable numbers."""
    v = r.get(k, "")
    try:
        f = float(v)
    except ValueError:
        return None
    return None if f != f or f == float("inf") else f


def compare(tables, names):
    """Per-arm drift between the first table and each later one."""
    base = tables[0]
    arms = sorted({a for _, a in base})
    print("%-16s %5s %7s %9s %9s %7s %7s" %
          ("arm", "n", "moved", "|d| med", "|d| max", "d top1", "d best"))
    tot = [0, 0, 0, 0]
    for arm in arms:
        keys = [k for k in base if k[1] == arm and all(k in t for t in tables)]
        moved, d, f1, fb = 0, [], 0, 0
        for k in keys:
            rows = [t[k] for t in tables]
            vals = [tuple(num(r, c) for c in NUM) for r in rows]
            if any(v != vals[0] for v in vals[1:]):
                moved += 1
                for c in NUM:
                    a, b = num(rows[0], c), num(rows[-1], c)
                    if a is not None and b is not None:
                        d.append(abs(a - b))
            f1 += any(r["hit_top1"] != rows[0]["hit_top1"] for r in rows[1:])
            fb += any(r["hit_best"] != rows[0]["hit_best"] for r in rows[1:])
        print("%-16s %5d %7d %9s %9s %7d %7d" %
              (arm, len(keys), moved,
               "%.3f" % statistics.median(d) if d else "-",
               "%.3f" % max(d) if d else "-", f1, fb))
        tot = [tot[0] + len(keys), tot[1] + moved, tot[2] + f1, tot[3] + fb]
    print("%-16s %5d %7d %9s %9s %7d %7d" % ("TOTAL", tot[0], tot[1], "", "", tot[2], tot[3]))

    if len(tables) >= 3:
        print("\nper-instance stability over %d passes (rows that moved at all):" % len(tables))
        cls = {"all identical": 0, "two distinct": 0, "three distinct": 0}
        unstable = []
        for k in sorted(base):
            if not all(k in t for t in tables):
                continue
            seen = {tuple(num(t[k], c) for c in NUM) for t in tables}
            n = len(seen)
            cls["all identical" if n == 1 else
                "two distinct" if n == 2 else "three distinct"] += 1
            if n > 1:
                unstable.append((k, n))
        for k, v in cls.items():
            print("  %-16s %5d" % (k, v))
        if unstable:
            print("  instances involved: %d distinct" %
                  len({k[0] for k, _ in unstable}))
            worst = sorted({k[0] for k, n in unstable if n == 3})
            if worst:
                print("  three distinct answers: %s" % ", ".join(worst[:8]))


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def bytes_mode(a, b):
    fa = {f for f in os.listdir(a) if f.endswith((".sdf", ".sdfgz", ".sd"))}
    fb = {f for f in os.listdir(b) if f.endswith((".sdf", ".sdfgz", ".sd"))}
    both = sorted(fa & fb)
    same = sum(digest(os.path.join(a, f)) == digest(os.path.join(b, f)) for f in both)
    print("%-28s %-28s %4d common %4d identical %4d differ" %
          (a, b, len(both), same, len(both) - same))
    if fa - fb:
        print("  only in %s: %d" % (a, len(fa - fb)))
    if fb - fa:
        print("  only in %s: %d" % (b, len(fb - fa)))
    return len(both) - same


def self_test():
    import tempfile
    hdr = "instance\tarm\ttop1_rmsd\tbest_rmsd\trmsd_cut\thit_top1\thit_best\n"
    a = hdr + "X\tsp\t1.0\t1.0\t2.0\t1\t1\nY\tsp\t3.0\t3.0\t2.0\t0\t0\n"
    b = hdr + "X\tsp\t1.0\t1.0\t2.0\t1\t1\nY\tsp\t1.5\t1.5\t2.0\t1\t1\n"
    c = hdr + "X\tsp\t1.0\t1.0\t2.0\t1\t1\nY\tsp\t9.0\t9.0\t2.0\t0\t0\n"
    d = tempfile.mkdtemp()
    ps = []
    for name, body in (("a", a), ("b", b), ("c", c)):
        p = os.path.join(d, name + ".tsv")
        open(p, "w", newline="\n").write(body)
        ps.append(p)
    ta, tb, tc = (load(p) for p in ps)
    # X never moves; Y moves and flips both hit flags.
    assert num(ta[("Y", "sp")], "top1_rmsd") == 3.0
    assert num(load(ps[0])[("X", "sp")], "best_rmsd") == 1.0
    # inf and blank are not numbers, so they can never count as "unchanged".
    assert num({"top1_rmsd": "inf"}, "top1_rmsd") is None
    assert num({"top1_rmsd": ""}, "top1_rmsd") is None
    # Three tables: X identical in all three, Y distinct in all three.
    seenX = {tuple(num(t[("X", "sp")], c2) for c2 in NUM) for t in (ta, tb, tc)}
    seenY = {tuple(num(t[("Y", "sp")], c2) for c2 in NUM) for t in (ta, tb, tc)}
    assert len(seenX) == 1 and len(seenY) == 3, (seenX, seenY)
    print("self-test ok")


def main():
    if "--self-test" in sys.argv:
        return self_test() or 0
    if len(sys.argv) < 4:
        return print(__doc__) or 2
    mode = sys.argv[1]
    if mode == "scores":
        paths = sys.argv[2:]
        compare([load(p) for p in paths], paths)
        return 0
    if mode == "bytes":
        return 0 if bytes_mode(sys.argv[2], sys.argv[3]) >= 0 else 1
    return print("unknown mode %r" % mode) or 2


if __name__ == "__main__":
    sys.exit(main())
