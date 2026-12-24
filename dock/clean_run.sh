#!/bin/sh
# The free arms, rebuilt from scratch. Every output directory was moved aside
# first, so nothing here resumes: each driver's skip test finds no file and
# docks all 210 (204 for Smina, which cannot type Sr/Ba/Tl).
set -eu
cd "$(dirname "$0")/.."
export PATH=/home/suhotra/opt/mamba/envs/quadbind/bin:$PATH
# Gate: refuse to dock unless the inputs are the ones inputs.sha256 records.
# Same check the PowerShell drivers run; this covers a direct wsl.exe launch,
# which bypasses them. If the change is intended, re-record the manifest with
# python3 freeze_inputs.py --write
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
echo "=== rxdock $(date +%H:%M:%S)"
JOBS=16 sh dock/run_rxdock.sh || echo "WARN rxdock driver exited non-zero" >&2
echo "=== smina + vinardo, loose box $(date +%H:%M:%S)"
JOBS=24 sh dock/run_smina.sh  || echo "WARN smina driver exited non-zero" >&2
echo "=== smina + vinardo, Glide's box $(date +%H:%M:%S)"
JOBS=24 sh dock/run_tight.sh  || echo "WARN tight driver exited non-zero" >&2
echo "=== free arms done $(date +%H:%M:%S)"
