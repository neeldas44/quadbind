#!/bin/sh
# Replicate 2 of the four Smina arms, from inputs nothing has touched since
# replicate 1 was docked. Same seed (42), same single CPU, same
# exhaustiveness. Any row that differs between the two passes differs for no
# reason the benchmark controls, which is the number this run exists to get.
set -u
cd "$(dirname "$0")/.."
export PATH=/home/suhotra/opt/mamba/envs/quadbind/bin:$PATH
# Gate: refuse to dock unless the inputs are the ones inputs.sha256 records,
# program versions included. Verifying costs about a minute -- it hashes 3.2 GB
# over the drive mount -- so the first script to pass exports a marker and the
# ones it calls skip the repeat. Each run therefore checks once, not once per
# arm or once per instance.
if [ "${QUADBIND_INPUTS_VERIFIED:-}" != "1" ]; then
    if ! python3 freeze_inputs.py; then
        echo "ABORT: inputs do not match inputs.sha256 (above). If the change" >&2
        echo "       is intended: python3 freeze_inputs.py --write" >&2
        exit 1
    fi
    QUADBIND_INPUTS_VERIFIED=1
    export QUADBIND_INPUTS_VERIFIED
fi
echo "=== replicate 2 start $(date +%H:%M:%S)" >&2
JOBS=24 sh dock/run_smina.sh || echo "WARN smina driver exited non-zero" >&2
JOBS=24 sh dock/run_tight.sh  || echo "WARN tight driver exited non-zero" >&2
echo "=== replicate 2 done $(date +%H:%M:%S)" >&2
