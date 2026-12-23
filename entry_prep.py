"""One entry, from deposited coordinates to a prepared receptor and ligands.

Imported by prep_all.py and run under Schrodinger's python, which is the only
interpreter that has the structure API.

Model 1 only. prepwizard will happily prepare all twenty models of an NMR
ensemble, which costs twenty times the time and produces nineteen structures
nothing downstream will ever read: the benchmark scores against model 1 by
convention and the ensemble spread is already measured separately.
"""
import os
import subprocess

from schrodinger import structure

import prep_all as P


def _groups(st):
    """(chain, resnum, resname) -> centroid of that residue's heavy atoms."""
    out = {}
    for res in st.residue:
        pts = [(a.x, a.y, a.z) for a in res.atom if a.element != "H"]
        if pts:
            out[(res.chain, res.resnum, res.pdbres.strip())] = P.centroid(pts)
    return out


ATOM_CUT = 0.35     # A between a deposited atom and its prepared self


def _match_atoms(st, dep_pts, used):
    """Prepared atom indices sitting on the deposited ligand's atoms.

    Residue identity is the wrong handle for a metal complex. prepwizard
    breaks the Au-C bonds of a bis-carbene and gives the gold a residue of its
    own, so the ligand residue loses its metal, its centroid shifts by 1.5 A,
    and a centroid match refuses the entry -- which is what happened to 6H5R.

    Coordinates do not move: -noimpref means every heavy atom is still where
    the depositor put it. So each deposited atom is matched to the prepared
    atom standing on it, whatever residue preparation decided that atom
    belongs to now. Hydrogens come along by bond.
    """
    heavy = [a for a in st.atom if a.element != "H" and a.index not in used]
    got, miss = [], 0
    for p in dep_pts:
        best, sep = None, 1e9
        for a in heavy:
            d = P.dist((a.x, a.y, a.z), p)
            if d < sep:
                best, sep = a, d
        if best is not None and sep <= ATOM_CUT:
            got.append(best.index)
        else:
            miss += 1
    idx = set(got)
    for a in st.atom:
        if a.element == "H":
            for nb in a.bonded_atoms:
                if nb.index in idx:
                    idx.add(a.index)
                    break
    return sorted(idx), miss


def _indices(st, key):
    for res in st.residue:
        if (res.chain, res.resnum, res.pdbres.strip()) == key:
            return [a.index for a in res.atom]
    return []


def _res_atoms(st, key):
    for res in st.residue:
        if (res.chain, res.resnum, res.pdbres.strip()) == key:
            return list(res.atom)
    return []


def _read_first(path):
    """First model only."""
    for st in structure.StructureReader(path):
        return st
    return None


def _source(entry, wd):
    """Model 1 of the deposition, with any placed channel ions merged in."""
    src = None
    for ext in (".pdb", ".cif"):
        p = os.path.join("struct", entry + ext)
        if os.path.exists(p):
            src = p
            break
    if src is None:
        return None
    st = _read_first(src)
    if st is None:
        return None
    ions = os.path.join("ions_placed", entry + ".pdb")
    if os.path.exists(ions):
        extra = _read_first(ions)
        if extra is not None:
            st.extend(extra)
    out = os.path.join(wd, entry + "_in.mae")
    st.write(out)
    return out


def prepare_entry(entry, instances):
    """Prepare one entry. Returns a row dict; never raises.

    Never raises is load-bearing, not a nicety. The first full run died at
    entry 24 of 126 on a single malformed coordinate line, taking the other
    102 with it, because ThreadPoolExecutor.map re-raises in the parent. An
    overnight batch that stops on its first surprise is worth very little.
    """
    try:
        return _prepare_entry(entry, instances)
    except Exception as exc:                      # noqa: BLE001 - see above
        return {"pdb_id": entry, "status": "crashed", "rec_atoms": 0,
                "written": 0, "expected": len(instances),
                "note": "%s: %s" % (type(exc).__name__, exc),
                "line": "%-6s crashed      %s: %s"
                        % (entry, type(exc).__name__, exc)}


def _prepare_entry(entry, instances):
    # Resume: an entry whose receptor and every ligand already exist is left
    # alone, so a re-run after a crash costs nothing for the work already done.
    want = [os.path.join(P.LIG, i["ref_file"][:-4] + ".sdf") for i in instances]
    if (os.path.exists(os.path.join(P.REC, entry + ".mae"))
            and all(os.path.exists(f) for f in want)):
        return {"pdb_id": entry, "status": "cached", "rec_atoms": 0,
                "written": len(want), "expected": len(instances), "note": "",
                "line": "%-6s cached   lig=%d" % (entry, len(want))}
    wd = os.path.join(P.WORK, entry)
    os.makedirs(wd, exist_ok=True)
    log = os.path.join(wd, "prep.log")
    res = {"pdb_id": entry, "status": "ok", "rec_atoms": 0, "written": 0,
           "expected": len(instances), "note": ""}

    def fail(status, note):
        res["status"], res["note"] = status, note
        res["line"] = "%-6s %-12s %s" % (entry, status, note)
        return res

    src = _source(entry, wd)
    if src is None:
        return fail("no_input", "no struct/%s.pdb or .cif" % entry)
    cx = os.path.join(wd, entry + "_cx.mae")
    if not os.path.exists(cx):
        ok = P.run([os.path.join(P.S, "utilities", "prepwizard.exe"), src, cx,
                    "-noepik", "-noimpref", "-NOJOBID"], log)
        if not ok or not os.path.exists(cx):
            return fail("prepwizard_failed", "see " + log)
    st = _read_first(cx)
    if st is None:
        return fail("unreadable", cx)
    groups = _groups(st)

    # Ligands, matched atom by atom. taken[] stops a second instance of the
    # same component claiming the first one's atoms.
    taken = set()
    for inst in instances:
        ref = os.path.join("dock", "ref", inst["ref_file"])
        dep = P.pdb_heavy(ref)
        if not dep:
            res["note"] = "empty reference " + inst["ref_file"]
            res["status"] = "partial"
            continue
        dep_pts = [p for pts in dep.values() for p in pts]
        idx, miss = _match_atoms(st, dep_pts, taken)
        if miss:
            res["status"] = "partial"
            res["note"] += ("%s: %d of %d atoms unmatched; "
                            % (inst["ref_file"], miss, len(dep_pts)))
            if miss > len(dep_pts) // 10:
                continue
        taken.update(idx)
        lig = st.extract(idx)
        heavy = [a for a in lig.atom if a.element != "H"]
        name = inst["ref_file"][:-4]
        out = os.path.join(P.LIG, name + ".sdf")
        metal = sorted({a.element for a in heavy} & P.METALS)
        if metal:
            # Section 4: metal complexes bypass LigPrep. Epik has no business
            # guessing the protonation of a coordination sphere.
            lig.write(out)
        else:
            raw = os.path.join(wd, name + "_raw.mae")
            done = os.path.join(wd, name + "_lp.sdf")
            lig.write(raw)
            P.run([os.path.join(P.S, "ligprep.exe"), "-imae", raw,
                   "-osd", done, "-epik", "-ph", P.PH, "-pht", P.PHT,
                   "-s", "1", "-g", "-bff", "16", "-WAIT", "-NOJOBID"], log)
            if os.path.exists(done) and os.path.getsize(done) > 0:
                first = _read_first(done)
                if first is None:
                    lig.write(out)
                    res["note"] += name + " ligprep empty, deposited used; "
                else:
                    first.write(out)
            else:
                lig.write(out)
                res["note"] += name + " ligprep failed, deposited used; "
        # Three formats from one prepared structure, all written by the same
        # writer: .mae for Glide, .sdf for Smina, .mol2 for RxDock. Converting
        # between them with openbabel instead would re-perceive the bonds, and
        # openbabel has already been caught doing that wrong on this set.
        made = _read_first(out)
        if made is not None:
            made.write(os.path.join(P.LIG, name + ".mae"))
            made.write(os.path.join(P.LIG, name + ".mol2"))
        res["written"] += 1

    # Receptor: exactly the residues dock/receptor/<entry>.pdb holds, which is
    # the benchmark's own definition of the target, matched the same way.
    want = P.pdb_heavy(os.path.join("dock", "receptor", entry + ".pdb"))
    keep, missing = [], 0
    avail = {k: v for k, v in groups.items()
             if not any(a.index in taken for a in _res_atoms(st, k))}
    for key, pts in want.items():
        k, sep = P.best_match(P.centroid(pts), avail)
        if k is None or sep > P.MATCH_CUT:
            missing += 1
            continue
        keep.extend(_indices(st, k))
        del avail[k]
    if missing:
        res["status"] = "partial"
        res["note"] += "%d receptor residues unmatched; " % missing
    if not keep:
        return fail("no_receptor", res["note"] or "nothing matched")
    rec = st.extract(keep)
    rec.write(os.path.join(P.REC, entry + ".mae"))
    rec.write(os.path.join(P.REC, entry + ".pdb"))
    res["rec_atoms"] = sum(1 for a in rec.atom if a.element != "H")
    res["line"] = ("%-6s %-8s rec=%-4d lig=%d/%d %s"
                   % (entry, res["status"], res["rec_atoms"], res["written"],
                      res["expected"], res["note"]))
    return res
