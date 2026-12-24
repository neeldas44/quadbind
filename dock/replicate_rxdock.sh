#!/bin/sh
# RxDock only, for the replicate. Same seed (-s 42), same run count, same
# cavity cache in dock/rxdock, which is deliberately left in place.
set -u
cd "$(dirname "$0")/.."
export PATH=/home/suhotra/opt/mamba/envs/quadbind/bin:$PATH
# Gate: refuse to dock unless the inputs are the ones inputs.sha256 records.
# Same check the PowerShell drivers run; this covers a direct wsl.exe launch,
# which bypasses them. If the change is intended, re-record the manifest with
# python3 freeze_inputs.py --write
if ! python3 freeze_inputs.py; then
    echo "ABORT: inputs do not match inputs.sha256" >&2
    exit 1
fi
echo "=== rxdock replicate start $(date +%H:%M:%S)" >&2
JOBS=16 sh dock/run_rxdock.sh || echo "WARN rxdock driver exited non-zero" >&2
echo "=== rxdock replicate done $(date +%H:%M:%S)" >&2
