"""Write Glide's grid and docking input files, one set per ligand instance.

Not per entry. 48 of the 126 entries hold more than one ligand, and their site
centres sit a median 18.3 A apart (max 81 A) -- different ends of the same
quadruplex, or different molecules in the asymmetric unit. One grid per entry
would dock half the benchmark into a box its ligand is not in, and Glide would
return poses rather than an error.

The centre is the deposited-ligand centroid and the outer box is span + 12,
exactly as MAESTRO.md section 3 specifies. The centroid is not the centre of
the ligand's bounding box -- they differ by up to 3.0 A (3QCR) -- so that
choice is checked rather than assumed: every instance must keep a margin
inside its own box, and the generator refuses to write a file that fails.

Every keyword here was checked against `glide.exe -gridgen-keywords` and
`-docking-keywords` on the installed Suite 2025-3, not against a tutorial, and
one grid was built end to end before any of this was generated in bulk.

Two things that check turned up:
  * the Windows launcher is glide.exe, not glide.bat
  * PRECISION in 2025-3 lists only SP and HTVS. XP still runs, and still loads
    GlideScore XP5.0, but it prints "XP mode is deprecated. Please use SP
    instead." The XP arm is written anyway, in its own directory, because that
    warning is a result to report rather than a reason to skip the comparison.

Reads dock/instances.tsv and dock/ref/. Writes glide/grid/<instance>.in,
glide/dock_sp/<instance>.in, glide/dock_xp/<instance>.in and the two drivers.
Run: python glide_inputs.py
"""
import os
import sys

GRID = os.path.join("glide", "grid")
# arm directory -> (precision, nucleic-acid mode). Four arms, because
# NUCLEIC_ACID_MODE is a protocol fork rather than a detail: it reweights
# electrostatics to 0.75 and van der Waals to 1.75, which on a polyanionic
# target with cationic ligands moves both scores and poses. Off is Glide's
# default and on is the mode written for this target class, so the benchmark
# runs both and reports the difference instead of picking one and hoping.
ARMS = {"dock_sp":    ("SP", False),
        "dock_sp_na": ("SP", True),
        "dock_xp":    ("XP", False),
        "dock_xp_na": ("XP", True)}
POSES = 10         # keep enough to report top-1 and best-of-N from one run
PAD = 6.0          # per side; matches prep_spec.PAD
MARGIN = 2.0       # a guard, not a quality bar: below this the box is only
                   # the ligand and the run is meaningless. The tightest
                   # instance in the set is 3CDM at 3.96 A, which is ample.
MAXBOX = 50.0      # Glide's own ceiling on the outer box
OUTER_OVER_INNER = 20.0
# The outer box must be at least the inner box plus 20 A, which is Glide's own
# default. Sizing it from the ligand's span plus padding alone gave 3R6R an
# outer box of 24.9 and Glide produced no pose at all; at 30.0, with the same
# inner box and the same ligand, it produced seven. The inner box makes no
# difference either way -- 14/24.9 still fails.
#
# This is empirical, not understood. Glide's documented rule, outer >= inner +
# ligand length, does not predict the failures: only 2 of the 41 no-pose
# entries violate it, against 21 of the 169 that docked. Rebuilding the 41 at
# inner + 20 recovers 13, including all three 6RNL instances, which had
# previously survived confgen, rigid docking, EXPANDED_SAMPLING and a foreign
# grid. Going further does not help: at inner + 26 the four stubborn entries
# tested recover none.
# shortcut: inner + 20 is the floor that recovered everything recoverable on
# this set, not a derived rule. Revisit if Schrodinger documents the real
# relationship, or if a later set fails with boxes that satisfy it.


def centroid(pts):
    n = float(len(pts))
    return [sum(p[i] for p in pts) / n for i in range(3)]


def ref_atoms(path):
    """Heavy-atom coordinates of a reference ligand."""
    out = []
    for l in open(path, encoding="utf-8"):
        if l.startswith(("ATOM", "HETATM")):
            out.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return out


def inner_box(span):
    """Glide's inner box, which bounds where the ligand CENTRE may sit.

    Integers only -- Glide rejects a fractional INNERBOX. The thresholds are
    section 3's: 10 A up to a 20 A span, then wider for the oversize set,
    because an elongated ligand whose centre is pinned to a 10 A cube cannot
    reach a pose that slides along the groove.
    """
    if span < 20.0:
        return 10
    return 12 if span < 24.0 else 14


def clearance(pts, cen, box):
    """Smallest gap between any ligand atom and the outer box wall."""
    return min(box / 2.0 - max(abs(p[i] - cen[i]) for p in pts)
               for i in range(3))


def grid_in(name, rec, cen, box, inner):
    return ("FORCEFIELD   OPLS4\n"
            "GRID_CENTER   %.3f, %.3f, %.3f\n"
            "GRIDFILE   %s\n"
            "INNERBOX   %d, %d, %d\n"
            "OUTERBOX   %.1f, %.1f, %.1f\n"
            "RECEP_FILE   %s\n"
            % (cen[0], cen[1], cen[2], "glide/grid/%s.zip" % name,
               inner, inner, inner, box, box, box, rec))


def dock_in(name, precision, nucleic):
    """A docking input file, with paths relative to its own directory.

    Glide has no output-directory keyword: <jobname>_lib.sdf and <jobname>.csv
    land in the directory the job was launched from. So the driver runs inside
    the arm directory and the paths here are written relative to it, which is
    the only arrangement that keeps 210 jobs x 4 arms from emptying their
    output into the project root.

    ligandlib_sd, not poseviewer: the pose file should hold the ligand alone,
    in SDF, because what reads it next is a plain Python RMSD script and not
    Maestro.

    NUCLEIC_ACID_MODE is written out even when it is False, which is Glide's
    own default. An input file that records the setting it is not using can be
    told apart from one written before anybody knew the setting existed.
    """
    return ("GRIDFILE   ../grid/%s.zip\n"
            "LIGANDFILE   ../../prep/lig/%s.mae\n"
            "FORCEFIELD   OPLS4\n"
            "PRECISION   %s\n"
            "DOCKING_METHOD   confgen\n"
            "POSE_OUTTYPE   ligandlib_sd\n"
            "POSES_PER_LIG   %d\n"
            "NUCLEIC_ACID_MODE   %s\n"
            % (name, name, precision, POSES, nucleic))


def selftest():
    assert inner_box(19.9) == 10 and inner_box(20.0) == 12
    assert inner_box(23.9) == 12 and inner_box(24.0) == 14
    pts = [(0, 0, 0), (4, 0, 0)]
    assert centroid(pts) == [2.0, 0.0, 0.0]
    # Clearance is measured from the centroid, not the box corner: a ligand
    # whose atoms sit 2 A off centre in a 20 A box has 8 A, not 10.
    assert abs(clearance(pts, [2.0, 0.0, 0.0], 20.0) - 8.0) < 1e-9
    # An off-centre centroid eats into the margin on one side only, and that
    # side is the one that matters.
    assert abs(clearance(pts, [3.0, 0.0, 0.0], 20.0) - 7.0) < 1e-9
    # 3CDM's real numbers: a 13.9 A span gives a 25.9 A box and 3.96 A of
    # clearance, which must pass. An earlier 4.0 A threshold dropped it.
    assert clearance(pts, [2.0, 0.0, 0.0], 25.9) > MARGIN
    d = dock_in("X", "SP", False)
    assert "GRIDFILE   ../grid/X.zip" in d
    assert "LIGANDFILE   ../../prep/lig/X.mae" in d
    assert "PRECISION   SP" in d and "ligandlib_sd" in d
    assert "PRECISION   XP" in dock_in("X", "XP", False)
    # Glide reads True/False, not 1/0 or true/false: Python's own repr of the
    # bool is what it wants, so the two must not drift apart.
    assert "NUCLEIC_ACID_MODE   False" in d
    assert "NUCLEIC_ACID_MODE   True" in dock_in("X", "SP", True)
    # Every arm must differ from every other, or two of them are the same run
    # under two names and the comparison is empty.
    made = {k: dock_in("X", pr, na) for k, (pr, na) in ARMS.items()}
    assert len(set(made.values())) == len(ARMS), "two arms are identical"
    txt = grid_in("X", "prep/rec/X.mae", [1.0, 2.0, 3.0], 30.2, 10)
    assert "GRID_CENTER   1.000, 2.000, 3.000" in txt
    assert "INNERBOX   10, 10, 10" in txt and "OUTERBOX   30.2" in txt
    assert "prep/rec/X.mae" in txt
    # The outer box never sits closer than 20 A above the inner box. A short
    # ligand used to produce 10/24.9, which Glide could not pose at all.
    for sp, want_inner in ((8.0, 10), (22.0, 12), (30.0, 14)):
        ib = inner_box(sp)
        ob = min(round(max(sp + 2 * PAD, ib + OUTER_OVER_INNER), 1), MAXBOX)
        assert ib == want_inner, (sp, ib)
        assert ob >= ib + OUTER_OVER_INNER, (sp, ib, ob)
    assert min(round(max(8.0 + 2 * PAD, 10 + OUTER_OVER_INNER), 1),
               MAXBOX) == 30.0
    print("self-test OK", file=sys.stderr)


# The launcher is glide.exe. There is no glide.bat on Windows -- checked
# against the files in the install directory, after a driver written from
# memory named the wrong one.
#
# And SCHRODINGER is not an environment variable here. The Windows installer
# does not set one; the Schrodinger Command Prompt shortcut sets it for its own
# shell, and Maestro never needs it. A driver that reads $env:SCHRODINGER fails
# on this machine with "Cannot bind argument to parameter 'Path' because it is
# null", which names neither Schrodinger nor the script. So the driver finds
# the install itself and says plainly what it wants when it cannot.
LAUNCH = """$glide = $null
if ($env:SCHRODINGER) { $glide = Join-Path $env:SCHRODINGER "glide.exe" }
if (-not $glide -or -not (Test-Path $glide)) {
    $found = Get-ChildItem "C:/Program Files" -Filter "Schrodinger*" -Directory -ErrorAction SilentlyContinue |
             Sort-Object Name -Descending |
             ForEach-Object { Join-Path $_.FullName "glide.exe" } |
             Where-Object { Test-Path $_ } | Select-Object -First 1
    if (-not $found) { throw "glide.exe not found. Set SCHRODINGER to your Schrodinger install directory." }
    $glide = $found
}
Write-Host "using $glide"

# Run at most $Jobs glide processes at once. Glide's own -HOST localhost runs
# one job; 210 grids at 25 s each is 87 minutes serially and 15 at six-way,
# and this machine has 32 cores. Raise $Jobs only as far as the licence
# allows: a token shortage shows up as a job that dies at once, so the script
# counts deaths and stops rather than burning through the whole list.
$script:procs = @()
function Wait-Slot([int]$keep) {
    while ($script:procs.Count -gt $keep) {
        Start-Sleep -Milliseconds 400
        $script:procs = @($script:procs | Where-Object { -not $_.HasExited })
    }
}
"""

GRID_DRIVER = """# Generate every Glide grid. Run from the project root: the paths inside the
# .in files are relative to the launch directory, which is what Glide's job
# control resolves them against.
#
#   powershell -File glide/run_grids.ps1 -Jobs 6
#
# Needs prep/rec/<pdb_id>.mae, exported from Maestro alongside the .pdb that
# check_prep.py reads. Glide will not take a .pdb, and will not take a .mae
# made by structconvert either: both fail at
#   FATAL mmlewis_apply(): Unable to handle mol 1
# because neither carries bond orders. Only a Protein Preparation Wizard run
# produces a receptor Glide will build a grid from. Verified on 1L1H: the
# converted file dies, the prepared one gives a 10 MB grid.
param([int]$Jobs = 1)
$ErrorActionPreference = "Stop"
""" + LAUNCH + """$missing = 0; $started = 0
foreach ($f in Get-ChildItem glide/grid/*.in | Sort-Object Name) {
    $rec = (Select-String -Path $f.FullName -Pattern '^RECEP_FILE\\s+(.*)$').Matches[0].Groups[1].Value.Trim()
    if (-not (Test-Path $rec)) { Write-Host "SKIP $($f.Name) -- no $rec"; $missing++; continue }
    if (Test-Path ("glide/grid/" + $f.BaseName + ".zip")) { continue }
    Wait-Slot ($Jobs - 1)
    $script:procs += Start-Process -FilePath $glide -PassThru -NoNewWindow `
        -ArgumentList @($f.FullName, "-WAIT", "-OVERWRITE", "-HOST", "localhost")
    $started++
    if ($started % 20 -eq 0) { Write-Host "started $started grids" }
}
Wait-Slot 0
$built = (Get-ChildItem glide/grid/*.zip -ErrorAction SilentlyContinue).Count
Write-Host "grids built: $built of 210; $missing skipped for want of a prepared receptor"
"""

DOCK_DRIVER = """# Dock every instance. Run from the project root; pass the arm.
#   powershell -File glide/run_dock.ps1 dock_sp      SP, Glide default
#   powershell -File glide/run_dock.ps1 dock_sp_na   SP, NUCLEIC_ACID_MODE
#   powershell -File glide/run_dock.ps1 dock_xp      XP, Glide default
#   powershell -File glide/run_dock.ps1 dock_xp_na   XP, NUCLEIC_ACID_MODE
#
# The job is launched from inside the arm directory, because Glide has no
# output-directory keyword: <jobname>_lib.sdf and <jobname>.csv are written
# wherever the job started. Running from the root would drop 840 files there.
#
# XP prints "XP mode is deprecated. Please use SP instead." and runs anyway,
# on GlideScore XP5.0. That warning belongs in the paper's methods.
param([Parameter(Mandatory=$true)][ValidateSet("dock_sp","dock_sp_na","dock_xp","dock_xp_na")][string]$Arm,
      [int]$Jobs = 1)
$ErrorActionPreference = "Stop"
""" + LAUNCH + """$root = (Get-Location).Path
$skipped = 0
Push-Location (Join-Path $root "glide/$Arm")
try {
    foreach ($f in Get-ChildItem *.in | Sort-Object Name) {
        $lig = "../../prep/lig/" + $f.BaseName + ".mae"
        $grd = "../grid/" + $f.BaseName + ".zip"
        if (-not (Test-Path $lig)) { Write-Host "SKIP $($f.BaseName) -- no prepared ligand"; $skipped++; continue }
        if (-not (Test-Path $grd)) { Write-Host "SKIP $($f.BaseName) -- no grid"; $skipped++; continue }
        if ((Test-Path ($f.BaseName + "_lib.sdfgz")) -or (Test-Path ($f.BaseName + "_lib.sdf"))) { continue }
        Wait-Slot ($Jobs - 1)
        $script:procs += Start-Process -FilePath $glide -PassThru -NoNewWindow `
            -ArgumentList @($f.Name, "-WAIT", "-OVERWRITE", "-HOST", "localhost")
    }
    Wait-Slot 0
} finally { Pop-Location }
Write-Host "${Arm}: $skipped of 210 instances skipped"
"""


def main():
    selftest()
    os.makedirs(GRID, exist_ok=True)
    for d in ARMS:
        os.makedirs(os.path.join("glide", d), exist_ok=True)
    rows = [l.rstrip("\n").split("\t")
            for l in open(os.path.join("dock", "instances.tsv"),
                          encoding="utf-8")]
    h = {c: i for i, c in enumerate(rows[0])}
    tight, wrote, worst = [], 0, (99.0, "-")
    for r in rows[1:]:
        name = r[h["ref_file"]][:-4]
        pts = ref_atoms(os.path.join("dock", "ref", r[h["ref_file"]]))
        cen = centroid(pts)
        span = float(r[h["lig_span_A"]])
        inner = inner_box(span)
        box = min(round(max(span + 2 * PAD, inner + OUTER_OVER_INNER), 1),
                  MAXBOX)
        gap = clearance(pts, cen, box)
        if gap < worst[0]:
            worst = (gap, name)
        if gap < MARGIN:
            tight.append((name, round(gap, 1)))
            continue
        rec = "prep/rec/%s.mae" % r[h["pdb_id"]]
        open(os.path.join(GRID, name + ".in"), "w", encoding="utf-8",
             newline="\n").write(grid_in(name, rec, cen, box, inner))
        for d, (prec, na) in ARMS.items():
            open(os.path.join("glide", d, name + ".in"), "w",
                 encoding="utf-8",
                 newline="\n").write(dock_in(name, prec, na))
        wrote += 1
    for fn, txt in (("run_grids.ps1", GRID_DRIVER),
                    ("run_dock.ps1", DOCK_DRIVER)):
        with open(os.path.join("glide", fn), "w",
                  encoding="utf-8", newline="\r\n") as fh:
            fh.write(txt)
    print("%d grids and %d docking inputs written under glide/"
          % (wrote, wrote * len(ARMS)))
    print("tightest box: %s has %.1f A between ligand and wall"
          % (worst[1], worst[0]))
    for name, gap in tight:
        print("NOT WRITTEN %s -- only %.1f A between ligand and box wall"
              % (name, gap))
    return 1 if tight else 0


if __name__ == "__main__":
    sys.exit(main())
