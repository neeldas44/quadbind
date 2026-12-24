#!/bin/sh
# Smina and Vinardo again with Glide's own box rule. Separate output dirs, so
# the loose-box results survive for the comparison.
set -eu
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

mkdir -p out/smina_tight out/vinardo_tight
BOX=tight JOBS=${JOBS:-8} sh dock/run_smina.sh
echo "smina_tight=$(ls out/smina_tight/*.sdf 2>/dev/null | wc -l) vinardo_tight=$(ls out/vinardo_tight/*.sdf 2>/dev/null | wc -l)"
