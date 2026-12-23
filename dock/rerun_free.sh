#!/bin/sh
# The free programs, after metal_fix. Kept as a FILE because passing this
# inline through PowerShell expands $PATH into the Windows path, and
# "Program Files (x86)" makes bash die on an unexpected `(`.
set -eu
cd "$(dirname "$0")/.."
export PATH=/home/suhotra/opt/mamba/envs/quadbind/bin:$PATH
JOBS=${JOBS:-8} sh dock/run_rxdock.sh
JOBS=${JOBS:-8} sh dock/run_smina.sh
echo "rxdock=$(ls out/rxdock/*.sd 2>/dev/null | wc -l) smina=$(ls out/smina/*.sdf 2>/dev/null | wc -l) vinardo=$(ls out/vinardo/*.sdf 2>/dev/null | wc -l)"
