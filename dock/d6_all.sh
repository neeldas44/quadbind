#!/bin/sh
# Run DOCK 6 over every instance, for one charge model.
#   PAR=8 dock/d6_all.sh eem  /home/suhotra/d6out/eem
#
# Parallelism is bounded by MEMORY, not cores: dock6 was measured at 1.19 GB
# resident on 25 December (the earlier 813 MB figure was low), and this machine
# reports ~11 GB with a GROMACS run already resident, so 6 is the working
# ceiling even though there are 32 cores. Raising it starts the OOM killer
# mid-run and leaves a silently incomplete arm, which is worse than a slow one.
#
# Scheduling is a POOL, not a barrier. The first version waited for all PAR
# jobs before starting the next PAR, so a batch advanced only when its slowest
# member finished. Runtimes here span 136 s (median) to 4672 s (max), so one
# straggler idled every other slot: 54 instances consumed 4.5 h of CPU that
# packs into 34 min across 8 slots, but took 156 min of wall clock -- 4.6x
# waste, with average concurrency 1.7 of 8. xargs -P keeps every slot full.
set -u
CHG="${1:?charge model}"; ROOT="${2:?output root}"; ARM="${3:-grid}"
Q=${QUADBIND:-/mnt/d/Kushi/quadbind}
PAR=${PAR:-6}
# A script invoked through `wsl.exe -- sh -lc` inherits NONE of the project
# environment, so obabel and python3 are both absent from PATH. A whole
# 80-run sweep died one instance at a time on exactly this. Set it here and
# assert, so a missing tool stops the run instead of emptying it.
PATH=${QUADBIND_ENV:-/home/suhotra/opt/mamba/envs/quadbind/bin}:$PATH
export PATH
for t in obabel python3; do
    command -v "$t" >/dev/null || { echo "FATAL: $t not on PATH" >&2; exit 2; }
done
mkdir -p "$ROOT" || exit 2
LIST="$ROOT/.instances"
awk -F'\t' 'NR>1{print $1"_"$2"_"$3$4}' "$Q/dock/instances.tsv" | sort -u > "$LIST"
echo "instances: $(wc -l < "$LIST")  charge: $CHG  arm: $ARM  parallel: $PAR"

# d6_run.sh opens with `rm -rf "$OUT"`, so the skip guard below is
# load-bearing: without it a relaunch DELETES every finished run.
export Q ROOT CHG ARM
xargs -P "$PAR" -I@ sh -c '
    inst="$1"
    d="$ROOT/$inst"
    if [ -s "$d/out_scored.mol2" ]; then echo "$inst skip (done)"; exit 0; fi
    if sh "$Q/dock/d6_run.sh" "$inst" "$CHG" "$d" "$ARM" 2>>"$ROOT/failures.log"
    then echo "$inst ok"
    else echo "$inst FAILED exit=$?" >> "$ROOT/failures.log"
    fi
    exit 0
' _ @ < "$LIST"
echo "done. poses: $(find "$ROOT" -name out_scored.mol2 | wc -l) of $(wc -l < "$LIST")"
echo "failures:"; sort "$ROOT/failures.log" 2>/dev/null | uniq -c | sort -rn | head -20
