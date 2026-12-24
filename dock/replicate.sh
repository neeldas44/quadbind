#!/bin/sh
# Replicate 2 of the four Smina arms, from inputs nothing has touched since
# replicate 1 was docked. Same seed (42), same single CPU, same
# exhaustiveness. Any row that differs between the two passes differs for no
# reason the benchmark controls, which is the number this run exists to get.
set -u
cd "$(dirname "$0")/.."
export PATH=/home/suhotra/opt/mamba/envs/quadbind/bin:$PATH
echo "=== replicate 2 start $(date +%H:%M:%S)" >&2
JOBS=24 sh dock/run_smina.sh || echo "WARN smina driver exited non-zero" >&2
JOBS=24 sh dock/run_tight.sh  || echo "WARN tight driver exited non-zero" >&2
echo "=== replicate 2 done $(date +%H:%M:%S)" >&2
