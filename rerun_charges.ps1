# Re-dock after the I6K (+0 -> +2) and H9C 9B6Z (+0 -> +2) charges were
# settled. Five instances, nine arms. The drivers resume-skip everything else.
$ErrorActionPreference = "Continue"
New-Item -ItemType Directory -Force logs | Out-Null
$log = "logs/rerun_charges.log"
function Say($m) { $t = Get-Date -Format "HH:mm:ss"; "$t  $m" | Tee-Object -FilePath $log -Append }

foreach ($arm in @("dock_sp", "dock_sp_na", "dock_xp", "dock_xp_na")) {
    Say "glide $arm"
    powershell -NoProfile -File glide/run_dock.ps1 $arm -Jobs 5 *>> "logs/${arm}_charges.log"
    Say ("  $arm now " + (Get-ChildItem "glide/$arm/*_lib.sdfgz" -ErrorAction SilentlyContinue).Count)
}

Say "free arms in WSL"
wsl.exe -- sh -lc 'sh /mnt/d/Kushi/quadbind/dock/rerun_charges.sh' *>> logs/free_charges.log
Say ("  rxdock " + (Get-ChildItem out/rxdock/*.sd).Count +
     "  smina " + (Get-ChildItem out/smina/*.sdf).Count +
     "  vinardo " + (Get-ChildItem out/vinardo/*.sdf).Count +
     "  smina_tight " + (Get-ChildItem out/smina_tight/*.sdf).Count +
     "  vinardo_tight " + (Get-ChildItem out/vinardo_tight/*.sdf).Count)
Say "done"
