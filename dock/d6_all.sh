#!/bin/sh
# Run DOCK 6 over every instance, for one charge model.
#   PAR=8 dock/d6_all.sh eem  /home/suhotra/d6out/eem
#
# Parallelism is bounded by MEMORY, not cores: dock6 peaked at 813 MB resident
# on a 124-atom ligand and this machine has ~11 GB, so 8 is the ceiling even
# though there are 32 cores. Raising it will start the OOM killer mid-run and
# leave a silently incomplete arm, which is worse than a slow one.
set -u
CHG="${1:?charge model}"; ROOT="${2:?output root}"; ARM="${3:-grid}"
Q=${QUADBIND:-/mnt/d/Kushi/quadbind}
PAR=${PAR:-8}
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

run_one() {
    inst="$1"
    d="$ROOT/$inst"
    # Already done? Leave it, so an interrupted run resumes instead of restarting.
    if [ -s "$d/out_scored.mol2" ]; then echo "$inst skip (done)"; return 0; fi
    sh "$Q/dock/d6_run.sh" "$inst" "$CHG" "$d" "$ARM" 2>>"$ROOT/failures.log"
    status=$?
    [ "$status" -eq 0 ] || echo "$inst FAILED exit=$status" >> "$ROOT/failures.log"
    return 0
}

n=0
while read -r inst; do
    run_one "$inst" &
    n=$((n + 1))
    [ $((n % PAR)) -eq 0 ] && wait
done < "$LIST"
wait
echo "done. poses: $(find "$ROOT" -name out_scored.mol2 | wc -l) of $(wc -l < "$LIST")"
echo "failures:"; sort "$ROOT/failures.log" 2>/dev/null | uniq -c | sort -rn | head -20
