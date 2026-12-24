# Amendment to the clean run: apply the EL9 carbene repair and re-dock that
# one instance in all nine arms.
#
# EL9's carbene carbon sits 2.18 A from its platinum unbonded, carrying two
# hydrogens the deposited compound (C20H15F2N4Pt, 544.4) does not have.
# metal_fix now bonds it, strips those two protons and sets +1, which the
# depositors' paper states directly: Pt1 is non-charged and becomes "a
# positive monovalent planar structure" on binding, losing its chloride.
#
# Run only after the clean pass has finished. Rewriting a ligand underneath
# it would split that pass across two input states.
$ErrorActionPreference = "Continue"
New-Item -ItemType Directory -Force logs | Out-Null
$log = "logs/el9_amend.log"
function Say($m) { $t = Get-Date -Format "HH:mm:ss"; "$t  $m" | Tee-Object -FilePath $log -Append }
$id = "6LNZ_EL9_A101"

# Hash every prepared ligand before and after. A dry run says EL9 is the only
# instance that changes; if anything else does, the clean pass just finished
# is no longer one input state and re-docking a single instance would hide it.
Say "hashing 210 prepared ligands"
$before = Get-ChildItem prep/lig/*.mae | ForEach-Object {
    "$($_.Name) $((Get-FileHash $_.FullName -Algorithm MD5).Hash)" }

Say "applying metal_fix (EL9 should be the only instance it changes)"
& "C:\Program Files\Schrodinger2025-3\run.exe" metal_fix.py *>> logs/el9_metalfix.log

$after = Get-ChildItem prep/lig/*.mae | ForEach-Object {
    "$($_.Name) $((Get-FileHash $_.FullName -Algorithm MD5).Hash)" }
$changed = @(Compare-Object $before $after |
             Where-Object { $_.SideIndicator -eq '=>' } |
             ForEach-Object { ($_.InputObject -split ' ')[0] })
Say ("changed ligand files: " + $(if ($changed.Count) { $changed -join ', ' } else { 'none' }))
if ($changed.Count -ne 1 -or $changed[0] -ne "$id.mae") {
    Say "ABORT: expected $id.mae and nothing else. Not re-docking."
    exit 1
}

Say "clearing $id in all nine arms"
foreach ($a in @("dock_sp","dock_sp_na","dock_xp","dock_xp_na")) {
    foreach ($ext in @("_lib.sdfgz",".csv","_skip.csv",".log")) {
        Remove-Item -Force -ErrorAction SilentlyContinue "glide/$a/$id$ext"
    }
}
foreach ($p in @("out/smina/$id.sdf","out/vinardo/$id.sdf","out/smina_tight/$id.sdf",
                 "out/vinardo_tight/$id.sdf","out/rxdock/$id.sd")) {
    Remove-Item -Force -ErrorAction SilentlyContinue $p
}

foreach ($a in @("dock_sp","dock_sp_na","dock_xp","dock_xp_na")) {
    Say "glide $a"
    powershell -NoProfile -File glide/run_dock.ps1 $a -Jobs 2 *>> "logs/${a}_el9.log"
    Say ("  $a poses: " + (Get-ChildItem "glide/$a/*_lib.sdfgz" -ErrorAction SilentlyContinue).Count + " of 210")
}
Say "free arms in WSL"
wsl.exe -- sh -lc 'sh /mnt/d/Kushi/quadbind/dock/el9_redock.sh' *>> logs/free_el9.log
Say ("  rxdock " + (Get-ChildItem out/rxdock/*.sd -ErrorAction SilentlyContinue).Count +
     "  smina " + (Get-ChildItem out/smina/*.sdf -ErrorAction SilentlyContinue).Count +
     "  vinardo " + (Get-ChildItem out/vinardo/*.sdf -ErrorAction SilentlyContinue).Count)
Say "el9 amendment done"
