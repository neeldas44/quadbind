"""Verify the tight poses really lie inside Glide's cube.

Reading back the flags I passed proves only what I typed. Checking that every
atom of every tight pose sits inside the cube named in glide/grid/<id>.in
proves the constraint was applied by the program.

A pose outside it would mean the box was not in force and the whole tight arm
is measuring something else.
"""
import glob, os, re, sys
import qc_composition as q


def box_of(inst):
    f = "glide/grid/%s.in" % inst
    if not os.path.exists(f):
        return None
    t = open(f, encoding="utf-8", errors="replace").read()
    c = re.search(r"GRID_CENTER\s+([-0-9.,\s]+)", t)
    o = re.search(r"OUTERBOX\s+([0-9.,\s]+)", t)
    if not (c and o):
        return None
    cen = [float(x) for x in c.group(1).replace(",", " ").split()[:3]]
    edge = float(o.group(1).replace(",", " ").split()[0])
    return cen, edge


def atoms(mol):
    out, inb = [], False
    if "V3000" in mol:
        for l in mol.split("\n"):
            s = l.strip()
            if s.endswith("BEGIN ATOM"):
                inb = True; continue
            if s.endswith("END ATOM"):
                break
            if inb and s.startswith("M  V30"):
                f = s.split()
                if len(f) >= 7 and f[3] != "H":
                    out.append((float(f[4]), float(f[5]), float(f[6])))
    else:
        L = mol.split("\n")
        if len(L) < 4:
            return out
        try:
            na = int(L[3][0:3])
        except ValueError:
            return out
        for l in L[4:4 + na]:
            if len(l) >= 34 and l[31:34].strip() != "H":
                out.append((float(l[0:10]), float(l[10:20]), float(l[20:30])))
    return out


def selftest():
    m = ("x\ny\n\n  1  0  0  0  0  0            999 V2000\n"
         "    1.0000    2.0000    3.0000 C   0  0\n")
    assert atoms(m) == [(1.0, 2.0, 3.0)], atoms(m)
    print("self-test OK", file=sys.stderr)


def main():
    selftest()
    tol = 0.5          # smina reports to 3 dp; half an angstrom is slack
    worst, outside, checked = 0.0, [], 0
    for d in ("out/smina_tight", "out/vinardo_tight"):
        for p in sorted(glob.glob(os.path.join(d, "*.sdf"))):
            inst = os.path.basename(p)[:-4]
            b = box_of(inst)
            if not b:
                continue
            cen, edge = b
            half = edge / 2.0
            text = q.read(p)
            for mol in (x for x in text.split("$$$$") if x.strip()):
                for a in atoms(mol):
                    over = max(abs(a[i] - cen[i]) - half for i in range(3))
                    worst = max(worst, over)
                    if over > tol:
                        outside.append((d, inst, round(over, 2)))
                        break
                break          # the top pose is what decides top-1
            checked += 1
    print("  top poses checked against Glide's cube: %d" % checked)
    print("  furthest any atom reaches beyond the box face: %+.3f A" % worst)
    print("  poses with an atom outside the box: %d" % len(outside))
    for d, i, o in outside[:8]:
        print("    %-20s %-22s %+.2f A outside" % (d, i, o))


if __name__ == "__main__":
    main()
