#!/bin/sh
# The free arms, after the I6K and H9C charges were settled. The per-arm
# drivers skip any instance whose output is already on disk, so this only
# redocks what rerun_charges.ps1 deleted.
set -eu
cd "$(dirname "$0")/.."
export PATH=/home/suhotra/opt/mamba/envs/quadbind/bin:$PATH
JOBS=${JOBS:-5} sh dock/run_rxdock.sh
JOBS=${JOBS:-5} sh dock/run_smina.sh
JOBS=${JOBS:-5} sh dock/run_tight.sh
