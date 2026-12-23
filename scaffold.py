"""Group the benchmark ligands by ring system, to see the effective sample size.

109 entries is only 109 independent tests if the ligands differ. G4 chemistry is
dominated by a handful of flat polycyclic cores -- acridines, porphyrins,
naphthalene diimides, phenanthrolines -- and one paper often deposits six
structures of the same core with different side arms. Counting entries without
counting scaffolds overstates what the benchmark measures.

No RDKit here, so the scaffold is computed the way Murcko defined it: delete
atoms of degree one until none are left, and what remains is the ring systems
plus the linkers between them. Side chains disappear, the core does not.

Two scaffolds are called the same when their ring sizes and their ring-atom
element counts match. That can merge two genuinely different cores with the
same shape, so the number it returns is a floor on diversity, not a precise
count -- which is the safe direction for deciding whether N is big enough.

Run: python scaffold.py
"""
import collections
import json
import re
import sys

ORGANIC = {"B", "C", "N", "O", "P", "S", "F", "I", "Cl", "Br"}


def parse(smiles):
    """SMILES to (elements, adjacency). Bond orders and charges are ignored.

    Only connectivity matters for a ring system, so this deliberately throws
    away everything else rather than pretending to be a full parser.
    """
    atoms, adj = [], []
    stack, ring, prev = [], {}, None
    i = 0
    while i < len(smiles):
        c = smiles[i]
        if c == "(":
            stack.append(prev)
            i += 1
            continue
        if c == ")":
            prev = stack.pop() if stack else None
            i += 1
            continue
        if c in "-=#$:/\\.":
            i += 1
            continue
        if c == "[":
            j = smiles.index("]", i)
            m = re.match(r"\[(\d*)([A-Za-z][a-z]?)", smiles[i:j + 1])
            el = m.group(2) if m else "C"
            i = j + 1
        elif c.isalpha():
            two = smiles[i:i + 2]
            if two in ("Cl", "Br"):
                el, i = two, i + 2
            else:
                el, i = c, i + 1
        elif c == "%":
            num = smiles[i + 1:i + 3]
            i += 3
            if num in ring:
                a, b = ring.pop(num), len(atoms) - 1
                adj[a].append(b)
                adj[b].append(a)
            else:
                ring[num] = len(atoms) - 1
            continue
        elif c.isdigit():
            if c in ring:
                a, b = ring.pop(c), len(atoms) - 1
                adj[a].append(b)
                adj[b].append(a)
            else:
                ring[c] = len(atoms) - 1
            i += 1
            continue
        else:
            i += 1
            continue
        atoms.append(el)
        adj.append([])
        cur = len(atoms) - 1
        if prev is not None:
            adj[prev].append(cur)
            adj[cur].append(prev)
        prev = cur
    return atoms, adj


def murcko(atoms, adj):
    """Atoms left after repeatedly deleting every atom with one neighbour."""
    alive = set(range(len(atoms)))
    deg = {i: len([n for n in adj[i] if n in alive]) for i in alive}
    changed = True
    while changed:
        changed = False
        for i in list(alive):
            if deg[i] <= 1:
                alive.discard(i)
                for n in adj[i]:
                    if n in alive:
                        deg[n] -= 1
                changed = True
    return alive


def ring_sizes(alive, adj):
    """Smallest cycle through each scaffold atom, as a sorted multiset."""
    sizes = []
    for s in sorted(alive):
        best = None
        seen = {s: 0}
        q = [(s, -1)]
        while q:
            node, parent = q.pop(0)
            for n in adj[node]:
                if n not in alive or n == parent:
                    continue
                if n in seen:
                    c = seen[node] + seen[n] + 1
                    if best is None or c < best:
                        best = c
                else:
                    seen[n] = seen[node] + 1
                    q.append((n, node))
        if best:
            sizes.append(best)
    return tuple(sorted(sizes))


def key(smiles):
    atoms, adj = parse(smiles)
    alive = murcko(atoms, adj)
    if not alive:
        return "acyclic"
    comp = collections.Counter(atoms[i] for i in alive)
    return "%d|%s|%s" % (len(alive), ",".join(str(x) for x in ring_sizes(alive, adj)),
                         ",".join("%s%d" % (e, n) for e, n in sorted(comp.items())))


def selftest():
    # Side chains must not change the scaffold.
    acr = "c1ccc2nc3ccccc3cc2c1"
    assert key(acr) == key("CCCCNc1ccc2nc3ccccc3cc2c1"), "side chain changed it"
    assert key(acr) == key("c1ccc2nc3ccccc3cc2c1CCN(C)C")
    # A different heteroatom pattern is a different scaffold.
    assert key(acr) != key("c1ccc2cc3ccccc3cc2c1"), "acridine == anthracene"
    # Ring count matters.
    assert key("c1ccccc1") != key(acr)
    # A molecule with no ring has no scaffold.
    assert key("CCCCO") == "acyclic"
    # Branches and ring-closure digits must parse.
    a, _ = parse("CC(C)(C)c1ccccc1")
    assert len(a) == 10, len(a)
    assert len(murcko(*parse("c1ccccc1"))) == 6
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    chem = json.load(open("ligand_chem.json"))
    rows = [l.rstrip("\n").split("\t")
            for l in open("maestro_runsheet.tsv", encoding="utf-8")][1:]
    ent = {}
    for r in rows:
        ent.setdefault(r[0], []).append(r)
    # The set that survives once ions are placed: non-metal, any tier.
    nometal = lambda v: not any("METAL" in x[17] for x in v)
    sets = {
        "all with a dockable ligand": list(ent),
        "deposited ions, non-metal": [e for e, v in ent.items()
                                      if int(v[0][6]) > 0 and nometal(v)],
        "ions deposited or placed, non-metal": [e for e, v in ent.items()
                                                if v[0][8] != "NONE" and nometal(v)],
        "  + tier A only": [e for e, v in ent.items()
                            if v[0][8] != "NONE" and nometal(v) and v[0][1] == "A"],
    }
    out = {}
    for label, entries in sets.items():
        comps = {r[3] for e in entries for r in ent[e]}
        keys = {}
        for c in comps:
            smi = (chem.get(c, {}).get("rcsb_chem_comp_descriptor") or {}).get("SMILES", "")
            keys.setdefault(key(smi) if smi else "?" + c, []).append(c)
        # Entries per scaffold, which is what redundancy really means.
        per = collections.Counter()
        for e in entries:
            ks = {key((chem.get(r[3], {}).get("rcsb_chem_comp_descriptor") or {})
                      .get("SMILES", "") or "") for r in ent[e]}
            for k in ks:
                per[k] += 1
        print("%-30s %3d entries  %3d ligands  %3d ring systems"
              % (label, len(entries), len(comps), len(keys)))
        out[label] = (entries, keys, per)
    print()
    entries, keys, per = out["ions deposited or placed, non-metal"]
    print("largest ring-system families in the dockable set:")
    for k, n in per.most_common(10):
        ligs = sorted(keys.get(k, []))
        print("   %3d entries  %2d ligands  %s" % (n, len(ligs), ", ".join(ligs[:9])))
    top = per.most_common(5)
    print("\ntop 5 families cover %d of %d entries (%.0f%%)"
          % (sum(n for _, n in top), len(entries),
             100.0 * sum(n for _, n in top) / len(entries)))
    with open("scaffolds.tsv", "w", encoding="utf-8", newline="") as fh:
        fh.write("ring_system_key\tn_entries\tn_ligands\tcomp_ids\n")
        for k, n in per.most_common():
            fh.write("%s\t%d\t%d\t%s\n"
                     % (k, n, len(keys.get(k, [])), ";".join(sorted(keys.get(k, [])))))
    return out


if __name__ == "__main__":
    main()
