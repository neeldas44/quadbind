#!/bin/sh
# The free arms for 6LNZ_EL9_A101 only. Its outputs are deleted first by
# el9_amend.ps1, so each driver's skip test re-docks that one instance and
# leaves the other 209 alone.
set -eu
cd "$(dirname "$0")/.."
export PATH=/home/suhotra/opt/mamba/envs/quadbind/bin:$PATH
JOBS=4 sh dock/run_rxdock.sh
JOBS=4 sh dock/run_smina.sh
JOBS=4 sh dock/run_tight.sh
