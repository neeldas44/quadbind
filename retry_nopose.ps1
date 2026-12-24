# Attempt 3 on every Glide arm's no-pose set. The drivers skip anything that
# already has a pose file, so this only re-runs the 104 that have none. Run
# on all four arms, not just SP: giving one arm more attempts than another is
# the bias this is meant to measure, not create.
$ErrorActionPreference = "Continue"
New-Item -ItemType Directory -Force logs | Out-Null
$log = "logs/retry_nopose.log"
function Say($m) { $t = Get-Date -Format "HH:mm:ss"; "$t  $m" | Tee-Object -FilePath $log -Append }
foreach ($arm in @("dock_sp", "dock_sp_na", "dock_xp", "dock_xp_na")) {
    Say "$arm"
    powershell -NoProfile -File glide/run_dock.ps1 $arm -Jobs 6 *>> "logs/${arm}_retry.log"
    Say ("  $arm now " + (Get-ChildItem "glide/$arm/*_lib.sdfgz" -ErrorAction SilentlyContinue).Count)
}
Say "done"
