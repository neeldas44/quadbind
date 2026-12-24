#!/bin/sh
# RxDock only, for the replicate. Same seed (-s 42), same run count, same
# cavity cache in dock/rxdock, which is deliberately left in place.
set -u
cd "$(dirname "$0")/.."
export PATH=/home/suhotra/opt/mamba/envs/quadbind/bin:$PATH
echo "=== rxdock replicate start $(date +%H:%M:%S)" >&2
JOBS=16 sh dock/run_rxdock.sh || echo "WARN rxdock driver exited non-zero" >&2
echo "=== rxdock replicate done $(date +%H:%M:%S)" >&2
