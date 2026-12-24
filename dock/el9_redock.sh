#!/bin/sh
# The five free arms. The clean run's chain died after rxdock (set -eu plus an
# xargs that exits 123 when any child fails), so smina, vinardo and both tight
# arms never started and rxdock is missing 16. Each driver skips an instance
# that already has output, so this fills exactly what is absent.
#
# A driver's non-zero exit is reported, never fatal: one arm failing must not
# skip the arms after it, which is the fault this run exists to repair.
set -u
cd "$(dirname "$0")/.."
export PATH=/home/suhotra/opt/mamba/envs/quadbind/bin:$PATH
JOBS=16 sh dock/run_rxdock.sh || echo "WARN rxdock driver exited non-zero" >&2
JOBS=24 sh dock/run_smina.sh  || echo "WARN smina driver exited non-zero" >&2
JOBS=24 sh dock/run_tight.sh  || echo "WARN tight driver exited non-zero" >&2
echo "free arms done: rxdock $(ls out/rxdock/*.sd 2>/dev/null | wc -l), smina $(ls out/smina/*.sdf 2>/dev/null | wc -l), vinardo $(ls out/vinardo/*.sdf 2>/dev/null | wc -l), smina_tight $(ls out/smina_tight/*.sdf 2>/dev/null | wc -l), vinardo_tight $(ls out/vinardo_tight/*.sdf 2>/dev/null | wc -l)" >&2
