# Rebuild both Glide arms with the corrected outer-box rule.
# The first run's grids and poses are kept in diag/run1 so the two can be
# compared: how much of the first pass's "Glide cannot pose this" was the box
# is itself a result.
$ErrorActionPreference = "Continue"
$log = "logs/rebuild.log"
function Say($m) {
    $line = "[{0}] {1}" -f (Get-Date -Format "HH:mm:ss"), $m
    $line | Tee-Object -FilePath $log -Append
}
function Count-Files($p) {
    (Get-ChildItem $p -ErrorAction SilentlyContinue | Measure-Object).Count
}
$WSLPATH = "/home/suhotra/opt/mamba/envs/quadbind/bin:/usr/local/bin:/usr/bin:/bin"

Say "building 210 grids with the corrected outer box"
powershell -NoProfile -File glide/run_grids.ps1 -Jobs 6 *>> "logs/grids2.log"
Say ("grids: {0} of 210" -f (Count-Files "glide/grid/*.zip"))

Say "docking: Glide SP"
powershell -NoProfile -File glide/run_dock.ps1 dock_sp -Jobs 6 *>> "logs/dock_sp2.log"
Say ("glide SP poses: {0}" -f (Count-Files "glide/dock_sp/*_lib.sdfgz"))

Say "docking: Glide XP"
powershell -NoProfile -File glide/run_dock.ps1 dock_xp -Jobs 6 *>> "logs/dock_xp2.log"
Say ("glide XP poses: {0}" -f (Count-Files "glide/dock_xp/*_lib.sdfgz"))

Say "scoring poses"
wsl -d Ubuntu -- bash -c "export PATH=$WSLPATH; cd /mnt/d/Kushi/quadbind && python3 score_poses.py" *>> "logs/score2.log"
Say "done"
Get-Content "logs/score2.log" -Tail 14
