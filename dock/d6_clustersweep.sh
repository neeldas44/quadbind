#!/bin/sh
# Paired test of cluster_rmsd_threshold. Usage: d6_clustersweep.sh <outroot> <n>
#
# Each threshold gets its OWN full run in its OWN directory. An earlier version
# prepared once and re-docked in place to reuse the grid; the second dock6
# crashed with std::out_of_range, the first run's out_scored.mol2 was still on
# disk, and the copy therefore duplicated it -- producing twelve perfectly
# identical pairs that looked like "the parameter does nothing". Re-preparing
# costs about 25 s per run and cannot fail that way.
set -u
ROOT="${1:?output root}"; N="${2:-24}"
Q=${QUADBIND:-/mnt/d/Kushi/quadbind}
PAR=${PAR:-7}
mkdir -p "$ROOT" || exit 2
awk -F'\t' 'NR>1{print $1"_"$2"_"$3$4}' "$Q/dock/instances.tsv" | sort -u | head -"$N" > "$ROOT/.list"
echo "sweeping $(wc -l < "$ROOT/.list") instances x [1.0 2.0] at $PAR parallel"

one() {
    inst="$1"; t="$2"
    d="$ROOT/$inst/t$t"
    CLUSTER_RMSD="$t" sh "$Q/dock/d6_run.sh" "$inst" eem "$d" grid \
        >/dev/null 2>>"$ROOT/skipped.log" || return 0
    # Only record a pose file dock6 actually wrote in THIS run.
    [ -s "$d/out_scored.mol2" ] && cp "$d/out_scored.mol2" "$ROOT/$inst/poses_$t.mol2"
}

n=0
while read -r inst; do
    mkdir -p "$ROOT/$inst"
    for t in 1.0 2.0; do
        one "$inst" "$t" &
        n=$((n + 1))
        [ $((n % PAR)) -eq 0 ] && wait
    done
done < "$ROOT/.list"
wait
# A pair is only usable if BOTH thresholds produced poses in their own run.
pairs=0
while read -r inst; do
    if [ -s "$ROOT/$inst/poses_1.0.mol2" ] && [ -s "$ROOT/$inst/poses_2.0.mol2" ]; then
        pairs=$((pairs + 1))
    fi
done < "$ROOT/.list"
echo "complete pairs: $pairs of $(wc -l < "$ROOT/.list")"
