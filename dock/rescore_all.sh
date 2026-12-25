#!/bin/sh
# Re-score every table this study quotes, under whatever METAL_RULE is current.
#
# Needed because the Smina replicate tables and the all-210 sensitivity table
# were scored under the old metal-bond rule, and a range quoted from them
# would then disagree with the canonical table beside it. Each pass is scored
# by swapping its directories onto the bare names score_poses.py reads, and
# swapping them back; the canonical table is re-scored last and checked, so a
# swap left half-done cannot pass silently.
set -eu
cd "$(dirname "$0")/.."
export PATH=/home/suhotra/opt/mamba/envs/quadbind/bin:$PATH
SMINA="smina vinardo smina_tight vinardo_tight"

swap() {   # swap FROM TO -- refuse to clobber. -e, not -d: excluded.tsv is a
           # file, and testing for a directory aborted the all-210 step.
    [ -e "$1" ] || { echo "ABORT: $1 missing" >&2; exit 1; }
    [ -e "$2" ] && { echo "ABORT: $2 exists" >&2; exit 1; }
    mv "$1" "$2"
}

for pass in ${PASSES:-rep2 rep3}; do
    echo "== scoring Smina $pass"
    for a in $SMINA; do
        swap "out/$a" "out/$a.__hold"
        swap "out/${a}_$pass" "out/$a"
    done
    POSE_RMSD_OUT="replicates/pose_rmsd.$pass.tsv" python3 score_poses.py >/dev/null
    for a in $SMINA; do
        swap "out/$a" "out/${a}_$pass"
        swap "out/$a.__hold" "out/$a"
    done
    echo "   replicates/pose_rmsd.$pass.tsv  $(wc -l < "replicates/pose_rmsd.$pass.tsv") rows"
done

echo "== scoring the all-210 table"
swap excluded.tsv excluded.tsv.__hold
POSE_RMSD_OUT=replicates/pose_rmsd.all210.tsv python3 score_poses.py >/dev/null
swap excluded.tsv.__hold excluded.tsv
echo "   replicates/pose_rmsd.all210.tsv  $(wc -l < replicates/pose_rmsd.all210.tsv) rows"

echo "== re-scoring the canonical table last, so a half-done swap cannot hide"
python3 score_poses.py >/dev/null
cp pose_rmsd.tsv replicates/pose_rmsd.rep1.tsv
echo "   pose_rmsd.tsv  $(wc -l < pose_rmsd.tsv) rows"
for a in $SMINA; do
    [ -d "out/$a" ] && [ -d "out/${a}_rep2" ] && [ -d "out/${a}_rep3" ] \
        || { echo "ABORT: out/$a set incomplete after swapping" >&2; exit 1; }
    [ -e "out/$a.__hold" ] && { echo "ABORT: out/$a.__hold left behind" >&2; exit 1; }
done
[ -f excluded.tsv ] && [ ! -e excluded.tsv.__hold ] || { echo "ABORT: excluded.tsv not restored" >&2; exit 1; }
echo "all directories restored"
