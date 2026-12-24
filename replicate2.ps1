# Replicate 2 of the four Glide arms and RxDock, from inputs nothing has
# touched since replicate 1 was docked.
#
# Why: the Smina replicate gives those four arms an error bar. Publishing an
# error bar for one program implies the others have none, which has not been
# measured -- Glide was shown deterministic on ONE instance re-run three
# times, and RxDock has never been tested at all. A reviewer who repeats
# either arm would find that before we did.
#
# dock/rxdock is NOT moved aside. Moving it on 24 December made 16 parallel
# workers race to rebuild the same receptor mol2 and cost 16 instances. The
# cavity cache is an input, like the grids; only the output directory moves.
$ErrorActionPreference = "Continue"
New-Item -ItemType Directory -Force logs | Out-Null
$log = "logs/replicate2.log"
function Say($m) { $t = Get-Date -Format "HH:mm:ss"; "$t  $m" | Tee-Object -FilePath $log -Append }

# Gate: refuse to dock unless the inputs are the ones inputs.sha256 records.
# A re-preparation between two runs moves the output for a reason that is not
# sampling, and the diff then reads as noise. The gate sits at the entry
# points, not in each leaf runner, so it costs one check per run.
# python on PATH here is the Microsoft Store stub, so the interpreter is named.
$py = "C:\Program Files\Python314\python.exe"
& $py freeze_inputs.py
if ($LASTEXITCODE -ne 0) {
    Say "ABORT: inputs do not match inputs.sha256 (above). If the change is"
    Say "       intended, re-record it with: python freeze_inputs.py --write"
    exit 1
}

Say "replicate 2 (glide + rxdock) start"

foreach ($d in @("glide/dock_sp", "glide/dock_sp_na", "glide/dock_xp", "glide/dock_xp_na", "out/rxdock")) {
    $r = "${d}_rep1"
    if (Test-Path $r) { Say "ABORT: $r already exists, refusing to overwrite replicate 1"; exit 1 }
    if (-not (Test-Path $d)) { Say "ABORT: $d missing"; exit 1 }
    Move-Item $d $r
    New-Item -ItemType Directory -Force $d | Out-Null
    # The Glide job files live INSIDE the arm directory, so moving it aside
    # takes the inputs with it and run_dock.ps1 would find zero *.in and dock
    # nothing -- silently, in about four seconds. Put them back, and check.
    if ($d -like "glide/*") {
        Copy-Item "$r/*.in" $d
        $n = (Get-ChildItem "$d/*.in" -ErrorAction SilentlyContinue).Count
        if ($n -ne 210) { Say "ABORT: $d has $n .in files, expected 210"; exit 1 }
        Say "  restored $n job files into $d"
    }
    Say ("preserved $r (" + (Get-ChildItem $r -File -ErrorAction SilentlyContinue).Count + " files)")
}

foreach ($arm in @("dock_sp", "dock_sp_na", "dock_xp", "dock_xp_na")) {
    Say "glide $arm"
    powershell -NoProfile -File glide/run_dock.ps1 $arm -Jobs 6 *>> "logs/${arm}_rep2.log"
    Say ("  $arm poses: " + (Get-ChildItem "glide/$arm/*_lib.sdfgz" -ErrorAction SilentlyContinue).Count + " of 210")
}

Say "rxdock in WSL"
wsl.exe -- sh -lc 'sh /mnt/d/Kushi/quadbind/dock/replicate_rxdock.sh' *>> logs/rxdock_rep2.log
Say ("  rxdock " + (Get-ChildItem out/rxdock/*.sd -ErrorAction SilentlyContinue).Count + " of 210")
Say "replicate 2 (glide + rxdock) done"
