"""Do the RMSD reference and the docked poses contain the same molecule?

obrms will happily print a number for two different molecules, so every RMSD
in this benchmark rests on an assumption nobody checked: that the reference
and the pose are the same compound with the same heavy atoms. This compares
heavy-atom element counts on both sides, per instance, per arm.

Composition, not atom order: obrms does its own graph matching, so the order
may differ freely, but the composition may not.
"""
import collections, gzip, os, sys

# All nine scored arms. This used to list five, so the two nucleic-acid-mode
# arms and the two tight-box arms were never composition-checked and the
# figure in QC2.md was quoted as what it measured rather than as current.
# Keep this in step with ARMS in score_poses.py: an arm that is scored but
# not checked here is an arm whose RMSDs rest on an unchecked assumption.
ARMS = {"glide_sp":      ("glide/dock_sp", "%s_lib.sdfgz"),
        "glide_sp_na":   ("glide/dock_sp_na", "%s_lib.sdfgz"),
        "glide_xp":      ("glide/dock_xp", "%s_lib.sdfgz"),
        "glide_xp_na":   ("glide/dock_xp_na", "%s_lib.sdfgz"),
        "rxdock":        ("out/rxdock", "%s.sd"),
        "smina":         ("out/smina", "%s.sdf"),
        "vinardo":       ("out/vinardo", "%s.sdf"),
        "smina_tight":   ("out/smina_tight", "%s.sdf"),
        "vinardo_tight": ("out/vinardo_tight", "%s.sdf")}


def first_mol(text):
    """Element counts of the heavy atoms of the FIRST molecule in an SDF."""
    lines = text.split("\n")
    if len(lines) < 4:
        return None
    counts = collections.Counter()
    c = lines[3]
    if "V3000" in c:
        inblock = False
        for l in lines:
            s = l.strip()
            if s.endswith("BEGIN ATOM"):
                inblock = True
                continue
            if s.endswith("END ATOM"):
                break
            if inblock:
                f = s.split()
                # M  V30 <idx> <element> x y z ...
                if len(f) >= 4:
                    counts[f[3]] += 1
    else:
        try:
            na = int(c[0:3])
        except ValueError:
            return None
        for l in lines[4:4 + na]:
            if len(l) >= 34:
                counts[l[31:34].strip()] += 1
    counts.pop("H", None)
    return counts


def read(path):
    op = gzip.open if path.endswith(".gz") or path.endswith("gz") else open
    try:
        with op(path, "rt", encoding="utf-8", errors="replace") as fh:
            return fh.read()
    except Exception as e:
        return ""


def selftest():
    v2 = ("x\n y\n\n  2  1  0  0  0  0            999 V2000\n"
          "    0.0000    0.0000    0.0000 C   0  0\n"
          "    0.0000    0.0000    1.0000 N   0  0\n")
    assert first_mol(v2) == collections.Counter({"C": 1, "N": 1}), first_mol(v2)
    v3 = ("x\n y\n\n  0  0  0  0  0  0            999 V3000\n"
          "M  V30 BEGIN ATOM\nM  V30 1 C 0 0 0 0\nM  V30 2 H 0 0 1 0\n"
          "M  V30 3 Ru 0 0 2 0\nM  V30 END ATOM\n")
    # H must be dropped, a two-letter element must survive intact
    assert first_mol(v3) == collections.Counter({"C": 1, "Ru": 1}), first_mol(v3)
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    rows = [l.rstrip("\n").split("\t")
            for l in open("dock/instances.tsv", encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    bad, checked, missing_ref = [], 0, []
    for r in rows[1:]:
        inst = r[h["ref_file"]][:-4]
        rp = "prep/ref/%s.sdf" % inst
        if not os.path.exists(rp):
            missing_ref.append(inst)
            continue
        ref = first_mol(read(rp))
        if not ref:
            missing_ref.append(inst)
            continue
        for arm, (d, pat) in ARMS.items():
            p = os.path.join(d, pat % inst)
            if not os.path.exists(p):
                continue
            pose = first_mol(read(p))
            checked += 1
            if pose != ref:
                diff = []
                for el in sorted(set(ref) | set(pose)):
                    if ref.get(el, 0) != pose.get(el, 0):
                        diff.append("%s %d->%d" % (el, ref.get(el, 0),
                                                   pose.get(el, 0)))
                bad.append((inst, arm, ", ".join(diff)))
    print("compared %d reference/pose pairs" % checked)
    print("mismatched composition: %d" % len(bad))
    for inst, arm, d in bad[:40]:
        print("  %-22s %-9s %s" % (inst, arm, d))
    if missing_ref:
        print("no usable reference: %d  %s"
              % (len(missing_ref), " ".join(missing_ref[:10])))


if __name__ == "__main__":
    main()
