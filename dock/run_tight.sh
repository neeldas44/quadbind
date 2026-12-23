#!/bin/sh
# Smina and Vinardo again with Glide's own box rule. Separate output dirs, so
# the loose-box results survive for the comparison.
set -eu
cd "$(dirname "$0")/.."
export PATH=/home/suhotra/opt/mamba/envs/quadbind/bin:$PATH
mkdir -p out/smina_tight out/vinardo_tight
BOX=tight JOBS=${JOBS:-8} sh dock/run_smina.sh
echo "smina_tight=$(ls out/smina_tight/*.sdf 2>/dev/null | wc -l) vinardo_tight=$(ls out/vinardo_tight/*.sdf 2>/dev/null | wc -l)"
