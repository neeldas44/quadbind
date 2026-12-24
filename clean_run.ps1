# One clean pass over all nine arms from the current inputs.
#
# Why: the previous headline was assembled across 23-24 December -- grids in
# one batch, most SP poses from the run after it, 13 from that evening's metal
# re-dock, 5 from the charge re-dock, 2 from an unintended retry -- and two
# poses existed that the earlier state of that history said should not. Every
# figure re-scored exactly, so this is provenance, not arithmetic.
#
# Kept as input, deliberately: prep/rec (final at 23 Dec 12:01), dock/ref
# (02:21), glide/grid (one batch, 14:15-14:40, after the receptors) and
# prep/lig (final after the charge settlement). Grids depend on the receptor
# and the reference ligand, not on prep/lig, so they are coherent with both.
$ErrorActionPreference = "Continue"
New-Item -ItemType Directory -Force logs | Out-Null
$log = "logs/clean_run.log"
function Say($m) { $t = Get-Date -Format "HH:mm:ss"; "$t  $m" | Tee-Object -FilePath $log -Append }

Say "clean run start"
foreach ($arm in @("dock_sp", "dock_sp_na", "dock_xp", "dock_xp_na")) {
    Say "glide $arm"
    powershell -NoProfile -File glide/run_dock.ps1 $arm -Jobs 6 *>> "logs/${arm}_clean.log"
    Say ("  $arm poses: " + (Get-ChildItem "glide/$arm/*_lib.sdfgz" -ErrorAction SilentlyContinue).Count + " of 210")
}
Say "free arms in WSL"
wsl.exe -- sh -lc 'sh /mnt/d/Kushi/quadbind/dock/clean_run.sh' *>> logs/free_clean.log
Say ("  rxdock " + (Get-ChildItem out/rxdock/*.sd -ErrorAction SilentlyContinue).Count +
     "  smina " + (Get-ChildItem out/smina/*.sdf -ErrorAction SilentlyContinue).Count +
     "  vinardo " + (Get-ChildItem out/vinardo/*.sdf -ErrorAction SilentlyContinue).Count +
     "  smina_tight " + (Get-ChildItem out/smina_tight/*.sdf -ErrorAction SilentlyContinue).Count +
     "  vinardo_tight " + (Get-ChildItem out/vinardo_tight/*.sdf -ErrorAction SilentlyContinue).Count)
Say "clean run done"
