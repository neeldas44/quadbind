#!/bin/sh
# Paired test of cluster_rmsd_threshold. Usage: d6_clustersweep.sh <outroot> <n>
#
# Each instance is prepared ONCE and then docked at each threshold against the
# identical surface, spheres and grid, so the only thing that differs between
# the paired runs is the parameter under test.
set -u
ROOT="${1:?output root}"; N="${2:-24}"
Q=${QUADBIND:-/mnt/d/Kushi/quadbind}
B=${DOCK6BIN:-/home/suhotra/dock6src/repo/bin}
PAR=${PAR:-7}
THRESHOLDS="1.0 2.0"
mkdir -p "$ROOT" || exit 2
awk -F'\t' 'NR>1{print $1"_"$2"_"$3$4}' "$Q/dock/instances.tsv" | sort -u | head -"$N" > "$ROOT/.list"
echo "sweeping $(wc -l < "$ROOT/.list") instances x [$THRESHOLDS] at $PAR parallel"

one() {
    inst="$1"; d="$ROOT/$inst"
    # First threshold also does the preparation, and keeps the grid.
    KEEP_GRID=1 CLUSTER_RMSD=1.0 sh "$Q/dock/d6_run.sh" "$inst" eem "$d" grid \
        >/dev/null 2>>"$ROOT/skipped.log" || return 0
    cp "$d/out_scored.mol2" "$d/poses_1.0.mol2" 2>/dev/null
    for t in 2.0; do
        sed -i "s|^cluster_rmsd_threshold .*|cluster_rmsd_threshold                 $t|" "$d/dock.in"
        ( cd "$d" && "$B/dock6" -i dock.in </dev/null >"dock_$t.log" 2>&1 )
        cp "$d/out_scored.mol2" "$d/poses_$t.mol2" 2>/dev/null
    done
    rm -f "$d/grid.nrg" "$d/grid.bmp" "$d/rec.ms"
    echo "$inst done"
}

n=0
while read -r inst; do
    one "$inst" &
    n=$((n + 1))
    [ $((n % PAR)) -eq 0 ] && wait
done < "$ROOT/.list"
wait
echo "prepared+docked: $(find "$ROOT" -name 'poses_2.0.mol2' | wc -l) instance pairs"
