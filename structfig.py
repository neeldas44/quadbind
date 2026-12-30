"""Render the two structural panels of Figure 7 with PyMOL.

Molecular graphics is the one thing the rest of figures.py cannot do, so this
drives the PyMOL already installed on the machine. It writes two ray-traced
PNGs; figures.py then lays them out with vector labels.

Panel A  7X8O_KPT_X101, the ranking failure. Glide SP generated the deposited
         pose to 0.45 A and ranked an END-FOR-END FLIP of it first, at 8.00 A.
         Both sit on the same tetrad face -- the axial shift is 0.29 A against
         a 12 A stack -- so this is not the 5'/3' swap one might assume from
         the magnitude. The view looks straight down the channel axis, which
         is the orientation that makes a flip visible.

Panel B  8AAD_LKO_A103, the search failure. No arm of the eleven solves it;
         the closest any gets is 4.0 A, and Glide SP's top-ranked pose --
         what a user would actually take away -- is 12.6 A out, its centroid
         10.4 A from the deposited one. This is what the hard set looks like.

Both exemplars are unflagged, deliberately: a reviewer cannot dismiss either
as a broken entry.

Run:  python3 structfig.py          (needs PyMOL; prints what it wrote)
      python3 structfig.py --self-test
"""
import io
import os
import math
import subprocess
import sys

# No numpy: it lives in the WSL environment and PyMOL runs on the Windows
# side, and this is three-element vector arithmetic.


def _sub(a, b):
    return [a[i] - b[i] for i in range(3)]


def _dot(a, b):
    return sum(a[i] * b[i] for i in range(3))


def _cross(a, b):
    return [a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]]


def _unit(a):
    n = math.sqrt(_dot(a, a))
    if n == 0:
        raise SystemExit("zero-length vector")
    return [x / n for x in a]

PYMOL = [r"C:\ProgramData\pymol\Scripts\pymol.exe",
         r"C:\ProgramData\pymol\PyMOLWin.exe"]
OUT = "panelA.png", "panelB.png"
W, H = 1500, 1150


def pymol():
    for p in PYMOL:
        if os.path.exists(p):
            return p
    raise SystemExit("PyMOL not found; looked in:\n  " + "\n  ".join(PYMOL))


def channel_axis(pdb):
    """Unit vector through the channel cations, and their midpoint."""
    K = []
    for ln in io.open(pdb, encoding="utf-8"):
        if ln.startswith(("ATOM", "HETATM")) and (
                ln[17:20].strip() == "K" or ln[12:16].strip() == "K"):
            K.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    if len(K) < 2:
        raise SystemExit("%s: need two channel cations to define the axis" % pdb)
    mid = [sum(k[i] for k in K) / float(len(K)) for i in range(3)]
    return _unit(_sub(K[-1], K[0])), mid


def sdf_centroid(path):
    """Heavy-atom centroid of a one-record V3000 SDF."""
    t = io.open(path, encoding="utf-8").read()
    body = t.split("M  V30 BEGIN ATOM")[1].split("M  V30 END ATOM")[0]
    pts = []
    for ln in body.strip().split("\n"):
        f = ln.split()
        if len(f) >= 7 and f[0] == "M" and f[3] != "H":
            pts.append([float(f[4]), float(f[5]), float(f[6])])
    return [sum(q[i] for q in pts) / float(len(pts)) for i in range(3)]


def face_view(pdb, ref_sdf):
    """Look down the channel from whichever end the deposited ligand sits on.

    Viewing from the other end puts the whole fold between the camera and the
    ligand, which is the thing the figure is about.
    """
    ax, org = channel_axis(pdb)
    if _dot(_sub(sdf_centroid(ref_sdf), org), ax) > 0:
        pass                       # ligand already on the +axis side
    else:
        ax = [-c for c in ax]
    return view_down(ax, org)


def view_down(axis, origin, dist=58.0):
    """PyMOL set_view looking along `axis`. Its rotation maps world to camera,
    so the axis becomes the camera's z and the third row is the axis itself."""
    w = list(axis)
    seed = [0.0, 0.0, 1.0]
    if abs(_dot(seed, w)) > 0.9:
        seed = [1.0, 0.0, 0.0]
    u = _unit(_cross(seed, w))
    v = _cross(w, u)
    R = [u[0], v[0], w[0],
         u[1], v[1], w[1],
         u[2], v[2], w[2]]
    return R + [0.0, 0.0, -dist] + list(origin) + \
        [dist - 28.0, dist + 28.0, -20.0]


def script(sf, outdir):
    j = lambda *p: os.path.join(*p).replace("\\", "/")
    view = ", ".join("%.4f" % x for x in
                     face_view("prep/rec/7X8O.pdb", j(sf, "7X8O_ref.sdf")))
    viewB = ", ".join("%.4f" % x for x in
                      face_view("prep/rec/8AAD.pdb", j(sf, "8AAD_ref.sdf")))
    return """
reinitialize
bg_color white
set ray_opaque_background, 1
set cartoon_ring_mode, 3
set cartoon_ring_finder, 1
set cartoon_nucleic_acid_mode, 4
set stick_radius, 0.17
set ray_shadows, 0
set antialias, 2
set orthoscopic, 1

# ---------------- panel A: the ranking failure, 7X8O
load %(recA)s, recA
load %(refA)s, refA
load %(bestA)s, bestA
load %(top1A)s, top1A
hide everything
show cartoon, recA
color grey80, recA
show spheres, recA and elem K
color purple, recA and elem K
set sphere_scale, 0.42, recA and elem K
show sticks, refA or bestA or top1A
color forest, refA
color deepteal, bestA
color firebrick, top1A
set_view (%(view)s)
turn x, -18
zoom refA or top1A, 7.5
set stick_radius, 0.26, refA or bestA or top1A
set cartoon_transparency, 0.45, recA
ray %(w)d, %(h)d
png %(outA)s, dpi=300

# ---------------- panel B: the search failure, 5HIX
reinitialize
bg_color white
set ray_opaque_background, 1
set cartoon_ring_mode, 3
set cartoon_ring_finder, 1
set cartoon_nucleic_acid_mode, 4
set stick_radius, 0.17
set ray_shadows, 0
set antialias, 2
set orthoscopic, 1
load %(recB)s, recB
load %(refB)s, refB
load %(rxB)s, rxB
hide everything
show cartoon, recB
color grey80, recB
show spheres, recB and elem K
color purple, recB and elem K
set sphere_scale, 0.42, recB and elem K
set stick_radius, 0.26, refB or rxB
set cartoon_transparency, 0.25, recB
show sticks, refB or rxB
color forest, refB
color firebrick, rxB
set_view (%(viewB)s)
turn x, -18
zoom refB or rxB, 6.0
ray %(w)d, %(h)d
png %(outB)s, dpi=300
""" % dict(recA=j("prep", "rec", "7X8O.pdb"), refA=j(sf, "7X8O_ref.sdf"),
           bestA=j(sf, "7X8O_best.sdf"), top1A=j(sf, "7X8O_top1.sdf"),
           recB=j("prep", "rec", "8AAD.pdb"), refB=j(sf, "8AAD_ref.sdf"),
           rxB=j(sf, "8AAD_top1.sdf"),
           view=view, viewB=viewB, w=W, h=H,
           outA=j(outdir, OUT[0]), outB=j(outdir, OUT[1]))


def _selftest():
    ax = [0.0, 0.0, 1.0]
    v = view_down(ax, [1.0, 2.0, 3.0])
    assert len(v) == 18, len(v)
    rows = [v[0:3], v[3:6], v[6:9]]
    # rows orthonormal, and the third row IS the axis: that is what points the
    # camera along the channel
    for i in range(3):
        for k in range(3):
            want = 1.0 if i == k else 0.0
            assert abs(_dot(rows[i], rows[k]) - want) < 1e-9, (i, k)
    assert [rows[0][2], rows[1][2], rows[2][2]] == ax, "axis must be column 3"
    assert v[12:15] == [1.0, 2.0, 3.0], v[12:15]
    # a seed parallel to the axis must not collapse the cross product
    v2 = view_down([0.0, 0.0, -1.0], [0.0, 0.0, 0.0])
    r2 = [v2[0:3], v2[3:6], v2[6:9]]
    for i in range(3):
        assert abs(_dot(r2[i], r2[i]) - 1.0) < 1e-9, i
    print("structfig self-test ok")


if __name__ == "__main__":
    if "--self-test" in sys.argv:
        _selftest(); raise SystemExit
    _selftest()
    sf = sys.argv[1] if len(sys.argv) > 1 else "."
    pml = os.path.abspath("_structfig.pml")
    io.open(pml, "w", encoding="utf-8", newline="\n").write(script(sf, os.path.abspath(".")))
    r = subprocess.run([pymol(), "-cq", pml], capture_output=True, text=True, timeout=900)
    if r.returncode != 0:
        print(r.stdout[-2000:]); print(r.stderr[-2000:])
        raise SystemExit("pymol failed (%d)" % r.returncode)
    os.unlink(pml)
    for f in OUT:
        if not os.path.exists(f):
            raise SystemExit("%s was not written" % f)
        print("  %s  %d bytes" % (f, os.path.getsize(f)))
