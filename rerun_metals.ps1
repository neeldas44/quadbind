# Re-dock after metal_fix: the 20 metal instances in every arm, then the two
# NUCLEIC_ACID_MODE arms, which have never been run at all.
#
# The per-arm drivers skip an instance whose output already exists, so the
# Glide calls here only pick up what was deleted. The _na arms are empty, so
# they run all 210.
$ErrorActionPreference = "Continue"
$log = "logs/rerun_metals.log"
New-Item -ItemType Directory -Force logs | Out-Null
function Say($m) { $t = Get-Date -Format "HH:mm:ss"; "$t  $m" | Tee-Object -FilePath $log -Append }

Say "metal re-dock: glide SP"
powershell -NoProfile -File glide/run_dock.ps1 dock_sp -Jobs 6 *>> logs/dock_sp_metal.log
Say ("  sp now " + (Get-ChildItem glide/dock_sp/*_lib.sdfgz).Count)

Say "metal re-dock: glide XP"
powershell -NoProfile -File glide/run_dock.ps1 dock_xp -Jobs 6 *>> logs/dock_xp_metal.log
Say ("  xp now " + (Get-ChildItem glide/dock_xp/*_lib.sdfgz).Count)

Say "free programs (rxdock, smina, vinardo) in WSL"
wsl -d Ubuntu -- bash -lc "cd /mnt/d/Kushi/quadbind && export PATH=/home/suhotra/opt/mamba/envs/quadbind/bin:`$PATH && JOBS=8 sh dock/run_rxdock.sh" *>> logs/rxdock_metal.log
wsl -d Ubuntu -- bash -lc "cd /mnt/d/Kushi/quadbind && export PATH=/home/suhotra/opt/mamba/envs/quadbind/bin:`$PATH && JOBS=8 sh dock/run_smina.sh" *>> logs/smina_metal.log
Say ("  rxdock " + (Get-ChildItem out/rxdock/*.sd).Count + "  smina " + (Get-ChildItem out/smina/*.sdf).Count + "  vinardo " + (Get-ChildItem out/vinardo/*.sdf).Count)

Say "NUCLEIC_ACID_MODE: SP"
powershell -NoProfile -File glide/run_dock.ps1 dock_sp_na -Jobs 6 *>> logs/dock_sp_na.log
Say ("  sp_na " + (Get-ChildItem glide/dock_sp_na/*_lib.sdfgz -ErrorAction SilentlyContinue).Count)

Say "NUCLEIC_ACID_MODE: XP"
powershell -NoProfile -File glide/run_dock.ps1 dock_xp_na -Jobs 6 *>> logs/dock_xp_na.log
Say ("  xp_na " + (Get-ChildItem glide/dock_xp_na/*_lib.sdfgz -ErrorAction SilentlyContinue).Count)

Say "done"
