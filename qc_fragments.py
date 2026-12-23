"""Count connected components in each docking input.

A metal complex whose dative bonds were never perceived is not one molecule:
it is a bare metal plus several disconnected organic pieces. RxDock and the
Vina family dock a single connected ligand, so they silently keep one piece
and drop the rest -- which is why 18 metal instances were scored as a fragment
against a whole-complex reference.
"""
import collections, sys


def components(path):
    """(n_components, largest_heavy, total_heavy) from a V2000 MDL file."""
    lines = open(path, encoding="utf-8", errors="replace").read().split("\n")
    na, nb = int(lines[3][0:3]), int(lines[3][3:6])
    el = [l[31:34].strip() for l in lines[4:4 + na]]
    adj = collections.defaultdict(set)
    for l in lines[4 + na:4 + na + nb]:
        a, b = int(l[0:3]) - 1, int(l[3:6]) - 1
        adj[a].add(b)
        adj[b].add(a)
    seen, comps = set(), []
    for i in range(na):
        if i in seen:
            continue
        stack, grp = [i], []
        seen.add(i)
        while stack:
            x = stack.pop()
            grp.append(x)
            for y in adj[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        comps.append(sum(1 for j in grp if el[j] != "H"))
    comps = [c for c in comps if c]
    return len(comps), max(comps), sum(comps)


def selftest():
    import tempfile, os
    # two disconnected atoms, no bonds -> two components
    t = tempfile.mktemp(suffix=".sdf")
    open(t, "w").write("a\nb\n\n  2  0  0  0  0  0            999 V2000\n"
                       "    0.0000    0.0000    0.0000 C   0  0\n"
                       "    0.0000    0.0000    5.0000 N   0  0\n")
    assert components(t) == (2, 1, 2), components(t)
    open(t, "w").write("a\nb\n\n  2  1  0  0  0  0            999 V2000\n"
                       "    0.0000    0.0000    0.0000 C   0  0\n"
                       "    0.0000    0.0000    1.0000 N   0  0\n"
                       "  1  2  1  0\n")
    assert components(t) == (1, 2, 2), components(t)
    os.unlink(t)
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    rows = [l.rstrip("\n").split("\t")
            for l in open("dock/instances.tsv", encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    split = []
    for r in rows[1:]:
        inst = r[h["ref_file"]][:-4]
        try:
            n, big, tot = components("prep/lig_v2000/%s.sdf" % inst)
        except Exception:
            continue
        if n > 1:
            split.append((inst, n, big, tot))
    print("inputs that are not a single connected molecule: %d of 210"
          % len(split))
    print("%-22s %5s %8s %6s  %s" % ("instance", "parts", "largest",
                                     "total", "fraction docked"))
    for inst, n, big, tot in split:
        print("%-22s %5d %8d %6d  %4.0f%%" % (inst, n, big, tot,
                                             100.0 * big / tot))


if __name__ == "__main__":
    main()
