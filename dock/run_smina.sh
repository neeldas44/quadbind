#!/bin/sh
# Smina, both scoring functions, over every QuadBind instance.
#
# Needs, from prep_all.py:
#   prep/rec/<pdb_id>.pdb          prepared receptor, hydrogens added, ions kept
#   prep/lig/<ref_file%.pdb>.sdf   one state per ligand
# dock/ref/*.pdb is NOT an input. It is the deposited answer key, kept
# untouched so the docked pose has something honest to be scored against.
#
# The box is centred on the reference ligand. That is standard for cognate
# redocking and it is also what the Glide grid does, so the three programs are
# asked the same question -- but it means this measures pose reproduction, not
# site finding. Say so in the paper.
#
#   JOBS=24 sh dock/run_smina.sh
#
# Columns are read by number, not by a positional `read` into ten variables.
# instances.tsv grew a `batch` column, and the old form silently slid the file
# name into the batch variable, so every single instance was skipped with
# "no prepared input" -- a loop that does nothing and exits 0.
set -eu
cd "$(dirname "$0")/.."
EX=${EX:-16}            # exhaustiveness; 16 is slow and reproducible
SEED=${SEED:-42}        # fixed, or none of this is repeatable
JOBS=${JOBS:-1}

one() {
    id=$1; pdb=$2; span=$3; ref=$4
    r="prep/rec/$pdb.pdb"
    l="prep/lig/$id.sdf"
    if [ ! -s "$r" ] || [ ! -s "$l" ]; then
        echo "skip $id (no prepared input)" >&2
        return 0
    fi
    # Two box rules, because the first one was not comparable to Glide.
    #
    # loose (the original): the box must hold the ligand in any orientation,
    #   so it is driven by the longest interatomic distance rather than a fixed
    #   20 A -- 31 instances here are larger than that. But --autobox_add is
    #   added to the reference ligand's own bounding box, so this gives an edge
    #   of roughly 2*span + 8: ~48 A for a 20 A ligand, fully searchable. Smina
    #   put 12 top poses more than 15 A from the site and Vinardo 11, out to
    #   21.4 A, while Glide and RxDock never exceeded 13.4 A. Part of the
    #   Smina deficit was therefore a harder question, not a worse function.
    #
    # tight: literally Glide's own box. Not a reimplementation of its rule --
    #   GRID_CENTER and OUTERBOX are read straight out of glide/grid/<id>.in,
    #   so both programs search the same cube in the same place and the
    #   comparison needs no argument about equivalence.
    #
    #   The first attempt at "tight" used --autobox_ligand with half the inner
    #   box added. That was wrong, and wrong in the direction that FLATTERS
    #   smina: an autobox is the reference ligand's bounding box, so it is
    #   anisotropic (median 1.47, up to 2.40) and its long axis is the crystal
    #   ligand's long axis. Such a box encodes the right answer's orientation,
    #   and for 52 of 210 instances the ligand could not even rotate inside it.
    #   Glide's box is a cube and encodes no orientation. Those results were
    #   discarded, not kept as an arm.
    #
    # Both boxes are kept as separate arms: overwriting one with the other
    # would destroy the evidence for how much of the deficit the box was worth.
    if [ "${BOX:-loose}" = tight ]; then
        gin="glide/grid/$id.in"
        if [ ! -f "$gin" ]; then
            echo "skip $id (no grid to copy the box from)" >&2
            return 0
        fi
        cen=$(awk '/^GRID_CENTER/{gsub(/,/," "); print $2, $3, $4}' "$gin")
        edge=$(awk '/^OUTERBOX/{gsub(/,/," "); print $2}' "$gin")
        set -- $cen
        box="--center_x $1 --center_y $2 --center_z $3 --size_x $edge --size_y $edge --size_z $edge"
        sfx="_tight"
    else
        add=$(awk -v s="$span" 'BEGIN{printf "%.1f", (s/2)+4}')
        box="--autobox_ligand dock/ref/$ref --autobox_add $add"
        sfx=""
    fi
    for sf in vina vinardo; do
        d=$( [ "$sf" = vina ] && echo smina || echo vinardo )
        d="$d$sfx"
        mkdir -p "out/$d"
        o="out/$d/$id.sdf"
        # Complete, not merely non-empty. If the run is killed mid-write -- a
        # reboot, or quitting the app this runs under -- the half-written file
        # is non-empty, and a plain -s test would skip it on resume and treat
        # a truncated pose list as finished. An SDF record ends with $$$$, so
        # require one before trusting the file.
        if [ -s "$o" ] && tail -c 200 "$o" | grep -q '\$\$\$\$'; then
            continue
        fi
        rm -f "$o"
        smina -r "$r" -l "$l" $box \
              --scoring "$sf" --exhaustiveness "$EX" --seed "$SEED" \
              --num_modes 10 --cpu 1 -o "$o" --log "out/$d/$id.log" \
            || echo "FAIL $id $sf" >&2
    done
}

if [ "${1:-}" = "--one" ]; then shift; one "$@"; exit 0; fi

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

mkdir -p out/smina out/vinardo
awk -F'\t' 'NR>1 {sub(/\.pdb$/, "", $11); print $11, $1, $8, $11".pdb"}' \
    dock/instances.tsv |
    xargs -P "$JOBS" -n 4 "$0" --one
echo "smina: $(ls out/smina/*.sdf 2>/dev/null | wc -l) vina, $(ls out/vinardo/*.sdf 2>/dev/null | wc -l) vinardo" >&2
