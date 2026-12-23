# Run everything that is left, in order, without waiting for a human between
# stages. Each stage logs to logs/<stage>.log and a failure in one does not
# stop the next: a night that loses Glide should still deliver Smina.
#
#   powershell -File night.ps1
#
# Stages: wait for preparation -> bonded answer key -> 210 grids -> Glide SP
#         -> Smina (vina, vinardo) -> RxDock -> pose RMSD -> summary.
# The three Glide stages are throttled to 6 because 12 preparation jobs already
# held this 32-core machine at 85%: the limit here is cores, not licences.
$ErrorActionPreference = "Continue"
Set-Location $PSScriptRoot
New-Item -ItemType Directory -Force -Path logs | Out-Null
$S = "C:\Program Files\Schrodinger2025-3"
$env:SCHRODINGER = $S
# A clean PATH, not the env prefix prepended to the inherited one. WSL passes
# the whole Windows PATH through, it contains "Program Files (x86)", and an
# unquoted export of it dies on the parenthesis before a single thing runs.
$WSLPATH = "/home/suhotra/opt/mamba/envs/quadbind/bin:/usr/local/bin:/usr/bin:/bin"
$started = Get-Date

function Say([string]$m) {
    $t = "{0:HH:mm:ss}" -f (Get-Date)
    Write-Host "[$t] $m"
    Add-Content -Path "logs/night.log" -Value "[$t] $m" -Encoding utf8
}

function Count-Files([string]$glob) {
    (Get-ChildItem $glob -ErrorAction SilentlyContinue | Measure-Object).Count
}

# --- 1. wait for prep_all.py -------------------------------------------------
# prep_all.py writes prep_all.tsv only after its last entry, so a file newer
# than this script's start is the one unambiguous signal that it finished.
# The fallback -- nothing running and the count still for five minutes --
# exists because the first full run died mid-way, and a night that waits four
# hours for a process that is already dead is a night thrown away.
Say "waiting for preparation to finish"
$last = -1; $still = 0
while ($true) {
    if ((Test-Path "prep_all.tsv") -and
        ((Get-Item "prep_all.tsv").LastWriteTime -gt $started)) {
        Say "prep_all.tsv written"; break
    }
    $busy = (Get-Process -ErrorAction SilentlyContinue |
             Where-Object { $_.ProcessName -match 'prepwizard|ligprep|impref|epik' }).Count
    $n = Count-Files "prep/rec/*.mae"
    if ($n -eq $last) { $still++ } else { $still = 0; $last = $n }
    if ($busy -eq 0 -and $still -ge 10) { Say "preparation appears to have stopped"; break }
    if (((Get-Date) - $started).TotalHours -gt 4) { Say "prep wait timed out"; break }
    Start-Sleep -Seconds 30
}

# One retry for stragglers. Resume makes this nearly free when nothing is
# missing, and it is the difference between 118 entries and 126 if the batch
# died on one bad file again.
if ((Count-Files "prep/rec/*.mae") -lt 126) {
    Say ("only {0} receptors -- retrying preparation" -f (Count-Files "prep/rec/*.mae"))
    & "$S\run.exe" prep_all.py --jobs 12 *>> "logs/prep_retry.log"
}
Say ("preparation done: {0} receptors, {1} ligands" -f (Count-Files "prep/rec/*.mae"), (Count-Files "prep/lig/*.sdf"))

# --- 2. receptors as mol2, for RxDock ---------------------------------------
# Written by Schrodinger from the prepared .mae so the bonds are the prepared
# bonds. Letting openbabel re-perceive them from a PDB is how a receptor picks
# up chemistry nobody chose.
Say "writing receptor mol2 files"
foreach ($f in Get-ChildItem prep/rec/*.mae -ErrorAction SilentlyContinue) {
    $o = [IO.Path]::ChangeExtension($f.FullName, ".mol2")
    if (-not (Test-Path $o)) {
        & "$S\utilities\structconvert.exe" $f.FullName $o *> $null
    }
}
Say ("receptor mol2: {0}" -f (Count-Files "prep/rec/*.mol2"))

# --- 3. the answer key, with bonds ------------------------------------------
Say "building bonded references"
& "$S\run.exe" ref_bonds.py *>> "logs/ref_bonds.log"
Say ("references: {0}" -f (Count-Files "prep/ref/*.sdf"))

# --- 4. verify the preparation before anything is docked into it ------------
Say "checking preparation"
& "C:\Program Files\Python314\python.exe" check_prep.py *>> "logs/check_prep.log"
Say "check_prep exit $LASTEXITCODE (see prep_check.tsv)"

# --- 5. Glide ----------------------------------------------------------------
Say "building grids"
powershell -NoProfile -File glide/run_grids.ps1 -Jobs 6 *>> "logs/grids.log"
Say ("grids: {0} of 210" -f (Count-Files "glide/grid/*.zip"))

Say "docking: Glide SP"
powershell -NoProfile -File glide/run_dock.ps1 dock_sp -Jobs 6 *>> "logs/dock_sp.log"
Say ("glide SP poses: {0}" -f (Count-Files "glide/dock_sp/*_lib.sdfgz"))

# --- 6. the two free programs, in WSL ---------------------------------------
# 24 workers, not 32: smina is given --cpu 1 each, and leaving headroom stops
# the box from thrashing while RxDock's cavity search runs.
Say "docking: Smina, vina and vinardo"
wsl -d Ubuntu -- bash -c "export PATH=$WSLPATH; cd /mnt/d/Kushi/quadbind && JOBS=24 sh dock/run_smina.sh" *>> "logs/smina.log"
Say ("smina: {0} vina, {1} vinardo" -f (Count-Files "out/smina/*.sdf"), (Count-Files "out/vinardo/*.sdf"))

Say "docking: RxDock"
wsl -d Ubuntu -- bash -c "export PATH=$WSLPATH; cd /mnt/d/Kushi/quadbind && JOBS=24 sh dock/run_rxdock.sh" *>> "logs/rxdock.log"
Say ("rxdock: {0}" -f (Count-Files "out/rxdock/*.sd"))

# --- 7. score ----------------------------------------------------------------
Say "scoring poses"
wsl -d Ubuntu -- bash -c "export PATH=$WSLPATH; cd /mnt/d/Kushi/quadbind && python3 score_poses.py" *>> "logs/score.log"
Say "done"
Get-Content "logs/score.log" -Tail 12
