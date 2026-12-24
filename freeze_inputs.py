"""Record, and later verify, every file a docking run reads.

Why this exists: the headline table is only reproducible if the inputs are
the ones it was produced from, and nothing in the pipeline checked that. The
EL9 amendment was guarded by an ad-hoc before/after hash of prep/lig alone;
the grids, receptors and references had no guard at all. A re-preparation
between two replicates would change Glide's output for a reason that is not
sampling, and the diff would be read as noise.

    python freeze_inputs.py --write    once, when the inputs are final
    python freeze_inputs.py            verify; exit 1 and name what moved

It also records the version of every program that produces a pose. Hashing
the inputs is not enough on its own: an upgrade of Schrodinger or of the
conda environment would change the output while every input file still
matched, and the diff would again read as noise. The versions are re-probed
on each verify rather than hashed from a file, because a stale version file
would match its own hash forever.
"""
import glob, hashlib, os, re, sys

TREES = ["prep/lig", "prep/rec", "prep/ref", "glide/grid", "dock/rxdock"]
FILES = ["dock/instances.tsv", "ligand_charges.tsv", "excluded.tsv"]
MANIFEST = "inputs.sha256"
SKIP = (".premetal", ".prestrip", ".bak")

# Where each version lives, Windows path first then the WSL path for the same
# thing. Both are reachable from both sides -- Windows reads the conda
# environment over \\wsl.localhost and WSL reads the suite under /mnt/c -- so
# one probe set covers every entry point rather than each platform checking
# only its own half.
SUITE = ["C:/Program Files/Schrodinger2025-3/version.txt",
         "/mnt/c/Program Files/Schrodinger2025-3/version.txt"]
CONDA = ["/home/suhotra/opt/mamba/envs/quadbind/conda-meta",
         "//wsl.localhost/Ubuntu/home/suhotra/opt/mamba/envs/quadbind/conda-meta"]
PACKAGES = ("smina", "rxdock", "openbabel")


def first(paths):
    for p in paths:
        if os.path.exists(p):
            return p
    return None


def tools():
    """name -> version, for every program that produces or scores a pose.

    A probe that cannot be reached returns "unreachable" rather than being
    dropped, so a verify run on a machine that cannot see one of them says so
    instead of quietly checking less than it did last time.
    """
    out = {}
    p = first(SUITE)
    out["schrodinger"] = (open(p, encoding="utf-8").read().strip()
                          if p else "unreachable")
    d = first(CONDA)
    for pkg in PACKAGES:
        if not d:
            out[pkg] = "unreachable"
            continue
        # conda-meta file names are <name>-<version>-<build>.json, and the
        # name may itself contain a hyphen, so anchor on the package name.
        hits = sorted(os.path.basename(f)[:-5]
                      for f in glob.glob(os.path.join(d, pkg + "-*.json"))
                      if re.match(re.escape(pkg) + r"-[0-9]", os.path.basename(f)))
        out[pkg] = hits[0] if len(hits) == 1 else ("ambiguous: %s" % hits
                                                   if hits else "absent")
    return out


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
    # The version probe must agree with itself too, and must not silently
    # return "unreachable" for everything, which would make the tool check
    # pass on a machine that can see none of the programs.
    t = tools()
    assert t == tools(), "version probe is not stable"
    live = [k for k, v in t.items() if v not in ("unreachable", "absent")]
    assert live, "no program version could be read at all"
    print("self-test OK: %d input files, %d of %d versions readable"
          % (len(a), len(live), len(t)), file=sys.stderr)


def main():
    selftest()
    write = "--write" in sys.argv
    now = {p: digest(p) for p in walk()}
    tl = tools()
    if write:
        with open(MANIFEST, "w", encoding="utf-8", newline="\n") as fh:
            for k in sorted(tl):
                fh.write("# tool %s %s\n" % (k, tl[k]))
            for p in sorted(now):
                fh.write("%s  %s\n" % (now[p], p))
        print("wrote %s: %d files, %d tool versions" % (MANIFEST, len(now), len(tl)))
        for k in sorted(tl):
            print("  %-12s %s" % (k, tl[k]))
        return 0
    if not os.path.exists(MANIFEST):
        print("no %s -- run --write first" % MANIFEST, file=sys.stderr)
        return 1
    was = {}
    wast = {}
    for line in open(MANIFEST, encoding="utf-8"):
        line = line.rstrip("\n")
        if line.startswith("# tool "):
            _, _, rest = line.partition("# tool ")
            k, _, v = rest.partition(" ")
            wast[k] = v
            continue
        d, _, p = line.partition("  ")
        was[p] = d
    bad_tools = []
    for k in sorted(set(wast) | set(tl)):
        a, b = wast.get(k, "not recorded"), tl.get(k, "no longer probed")
        if a == b:
            continue
        if b == "unreachable":
            print("NOT CHECKED %-12s recorded %s, cannot read it here" % (k, a))
            continue
        bad_tools.append(k)
        print("VERSION     %-12s was %s, now %s" % (k, a, b))
    changed = sorted(p for p in set(was) & set(now) if was[p] != now[p])
    gone = sorted(set(was) - set(now))
    added = sorted(set(now) - set(was))
    for label, items in (("CHANGED", changed), ("MISSING", gone), ("ADDED", added)):
        for p in items[:20]:
            print("%s %s" % (label, p))
        if len(items) > 20:
            print("%s ... and %d more" % (label, len(items) - 20))
    if changed or gone or added or bad_tools:
        print("inputs do NOT match %s" % MANIFEST)
        return 1
    print("inputs match %s: %d files unchanged, %d tool versions unchanged"
          % (MANIFEST, len(now), len(wast)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
