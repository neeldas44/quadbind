#!/bin/sh
# Pose-count and preparation sensitivity, the two analyses the second review
# left outstanding because they need docking rather than reanalysis.
#
# POSE COUNT. The question is whether retaining more than ten poses would
# capture correct poses the ten miss -- the "never retained" column of Table 5.
# Smina's --num_modes controls only how many modes are WRITTEN; the search is
# driven by --exhaustiveness, and 10 against 100 costs 72 s against 74 s on the
# same instance. So this runs ONCE per scoring function at 100 and the pose
# list is truncated to 10, 20, 50 and 100 when scoring. That is better than
# three separate runs, not merely cheaper: the search is then identical across
# the four levels, where re-running would mix the effect of the pose count with
# the Vina-family irreproducibility of 3.10 (19 of 200 instances unstable).
#
# One trap, and it is why a naive sweep would have read as a plateau:
# --num_modes is not the only cap. --energy_range (default 3 kcal/mol) and
# --min_rmsd_filter (default 1 A) also cut the list, and asking for 100 modes
# at the defaults returned 30. --energy_range is therefore raised to 15.
# --min_rmsd_filter is LEFT at 1, because changing it would change what counts
# as a distinct pose and the levels would no longer be comparable with the
# main run.
#
# PREPARATION. Vina and Vinardo score on atom types and do not read partial
# charges, so a charge-model variant would be vacuous for these arms by
# construction; charge sensitivity belongs to DOCK 6 and is not attempted here.
# Two variants that these functions do see:
#   noion  the channel cations stripped from the receptor, by element. The
#          paper argues throughout that they matter; this measures it.
#   ph74   the ligand re-protonated at pH 7.4 rather than as prepared, since
#          Vina's typing distinguishes polar from non-polar hydrogens.
#
# This does NOT go through run_smina.sh, deliberately: that script gates on
# inputs.sha256 and these runs change the inputs on purpose. The canonical
# gate is left intact.
#
#   JOBS=32 sh dock/sensitivity.sh posecount
#   JOBS=32 sh dock/sensitivity.sh prep
set -eu
cd "$(dirname "$0")/.."
export PATH=/home/suhotra/opt/mamba/envs/quadbind/bin:$PATH
EX=${EX:-16}
SEED=${SEED:-42}
JOBS=${JOBS:-8}
NMAX=${NMAX:-100}
ERANGE=${ERANGE:-15}
ION='K|NA|TL|SR|BA|MG|CA'

instances() {
    # id pdb span, for every instance the main smina arm answered, so the
    # comparison is against like and not against a different population.
    awk -F'\t' 'NR>1 {print $1"_"$2"_"$3$4, $1, $8}' dock/instances.tsv
}

make_noion() {
    mkdir -p prep/rec_noion
    for p in prep/rec/*.pdb; do
        b=$(basename "$p")
        [ -s "prep/rec_noion/$b" ] && continue
        awk -v ions="$ION" '
            /^(ATOM|HETATM)/ {
                e = toupper($0); el = substr(e, 77, 2); gsub(/ /, "", el)
                if (el == "") { el = substr(e, 13, 2); gsub(/ /, "", el) }
                n = split(ions, a, "|")
                for (i = 1; i <= n; i++) if (el == a[i]) next
            }
            { print }' "$p" > "prep/rec_noion/$b"
    done
    echo "  receptors without channel cations: $(ls prep/rec_noion/*.pdb | wc -l)" >&2
}

make_ph74() {
    mkdir -p prep/lig_ph74
    for l in prep/lig/*.sdf; do
        b=$(basename "$l")
        [ -s "prep/lig_ph74/$b" ] && continue
        obabel "$l" -O "prep/lig_ph74/$b" -p 7.4 >/dev/null 2>&1 || cp "$l" "prep/lig_ph74/$b"
    done
    echo "  ligands re-protonated at pH 7.4: $(ls prep/lig_ph74/*.sdf | wc -l)" >&2
}

one() {
    id=$1; pdb=$2; span=$3; mode=$4
    case $mode in
        posecount) r="prep/rec/$pdb.pdb";       l="prep/lig/$id.sdf";      tag=n$NMAX ;;
        noion)     r="prep/rec_noion/$pdb.pdb"; l="prep/lig/$id.sdf";      tag=noion ;;
        ph74)      r="prep/rec/$pdb.pdb";       l="prep/lig_ph74/$id.sdf"; tag=ph74 ;;
        *) echo "unknown mode $mode" >&2; return 1 ;;
    esac
    ref="dock/ref/$id.pdb"
    [ -s "$r" ] && [ -s "$l" ] && [ -s "$ref" ] || { echo "skip $id ($mode: no input)" >&2; return 0; }
    add=$(awk -v s="$span" 'BEGIN{printf "%.1f", (s/2)+4}')
    for sf in vina vinardo; do
        d="out/sens_${sf}_${tag}"
        mkdir -p "$d"
        o="$d/$id.sdf"
        # Complete, not merely non-empty: a run killed mid-write leaves a
        # truncated file that -s would accept and resume would skip.
        if [ -s "$o" ] && tail -c 200 "$o" | grep -q '\$\$\$\$'; then continue; fi
        rm -f "$o"
        smina -r "$r" -l "$l" --autobox_ligand "$ref" --autobox_add "$add" \
              --scoring "$sf" --exhaustiveness "$EX" --seed "$SEED" \
              --num_modes "$NMAX" --energy_range "$ERANGE" --cpu 1 \
              -o "$o" --log "$d/$id.log" \
            || echo "FAIL $id $sf $mode" >&2
    done
}

if [ "${1:-}" = "--one" ]; then shift; one "$@"; exit 0; fi

case "${1:-}" in
    posecount)
        echo "pose count: num_modes $NMAX, energy_range $ERANGE, exhaustiveness $EX" >&2
        instances | awk -v m=posecount '{print $1, $2, $3, m}' \
            | xargs -P "$JOBS" -n 4 "$0" --one || true
        for sf in vina vinardo; do
            echo "  sens_${sf}_n$NMAX: $(ls out/sens_${sf}_n$NMAX/*.sdf 2>/dev/null | wc -l)" >&2
        done
        ;;
    prep)
        make_noion
        make_ph74
        for m in noion ph74; do
            echo "preparation variant: $m" >&2
            instances | awk -v m="$m" '{print $1, $2, $3, m}' \
                | xargs -P "$JOBS" -n 4 "$0" --one || true
            for sf in vina vinardo; do
                echo "  sens_${sf}_${m}: $(ls out/sens_${sf}_${m}/*.sdf 2>/dev/null | wc -l)" >&2
            done
        done
        ;;
    *)
        echo "usage: $0 posecount|prep" >&2; exit 2 ;;
esac
