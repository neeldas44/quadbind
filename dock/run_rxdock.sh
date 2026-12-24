#!/bin/sh
# RxDock over every QuadBind instance. Linux or WSL2.
#
#   export MAMBA_ROOT_PREFIX=$HOME/opt/mamba
#   ~/opt/bin/micromamba run -n quadbind sh dock/run_rxdock.sh
#
# Everything odd in this script was found by running it, not by reading docs.
# RxDock 0.1.0 differs from every rDock tutorial online:
#   * the binaries are "rxcmd cavity-search" and "rxcmd dock", not rbcavity/rbdock
#   * the receptor parameter file is JSON, not RBT_PARAMETER_FILE_V1.00 text
#   * RBT_ROOT must be the directory CONTAINING data/, not the data directory;
#     point it one level too deep and RxDock feeds an empty stream to its JSON
#     parser and aborts with an error that names no file
#   * the receptor section needs topology-file AND coordinate-file, both the mol2
#   * obabel --partialcharge gasteiger silently converts 0 molecules here, and
#     RxDock does not want partial charges anyway: it assigns formal charges
#     itself from ionic-atom-charges.json
set -eu
cd "$(dirname "$0")/.."
# RxDock 0.1.0 reads V2000 MDL only. Schrodinger writes V3000, whose counts
# line is all zeros, so RxDock saw every ligand as atoms with no bonds and
# refused them one by one ("N15 makes too few bonds") -- 210 silent failures
# behind a >/dev/null. prep/lig_v2000 holds openbabel conversions, verified
# to match the originals in heavy-atom count and formal charge.
# -o is used verbatim, extension and all: RxDock appends nothing.
RBT_ROOT="$PWD/dock/rxdock_data"
export RBT_ROOT
[ -f "$RBT_ROOT/data/ionic-atom-charges.json" ] || {
    echo "run rxdock_params.py first (see its docstring)" >&2; exit 1; }
mkdir -p out/rxdock dock/rxdock
SEED=${SEED:-42}
N=${N:-10}          # same pose count as Glide and Smina, or best-of-N is not comparable
# Margin around the reference ligand ATOMS, not its centroid. Scaling this
# with the ligand span gave a 23,000 A^3 "cavity" that was the whole molecule,
# because a G-tetrad face is an exposed platform and cavity detection has
# nothing to enclose. 5 A gives ~1800 A^3, and is the analogue of Glide's
# inner box.
RADIUS=${RADIUS:-5.0}
root="$PWD"
JOBS=${JOBS:-1}

# Columns are taken by number. instances.tsv grew a `batch` column and the
# old ten-variable `read` slid the file name into it, so every instance was
# skipped as "no prepared input" and the script exited 0 having docked nothing.
one() {
    id=$1; pdb=$2; ref=$3
    [ -s "prep/rec/$pdb.pdb" ] && [ -s "prep/lig/$id.sdf" ] || {
        echo "skip $id (no prepared input)" >&2; return 0; }
    # Complete, not merely non-empty: a file half-written when a run is
    # killed is non-empty, and a plain -s test would skip it on resume and
    # treat a truncated pose list as finished. An SDF record ends with $$$$.
    if [ -s "out/rxdock/$id.sd" ] \
       && tail -c 200 "out/rxdock/$id.sd" | grep -q '\$\$\$\$'; then
        return 0
    fi
    rm -f "out/rxdock/$id.sd"

    # Prefer the mol2 Schrodinger wrote from the prepared receptor. openbabel
    # reading a PDB has to re-perceive every bond from distances alone, and on
    # this set it has already been caught getting that wrong ("N15 makes too
    # few bonds"). The fallback stays for a receptor prepared some other way.
    m="dock/rxdock/$pdb.mol2"
    if [ ! -s "$m" ]; then
        if [ -s "prep/rec/$pdb.mol2" ]; then cp "prep/rec/$pdb.mol2" "$m"
        else obabel -ipdb "prep/rec/$pdb.pdb" -omol2 -O "$m"; fi
    fi
    s="dock/rxdock/$id.sd"
    [ -s "$s" ] || obabel -ipdb "dock/ref/$ref" -osdf -O "$s"
    [ -s "$m" ] && [ -s "$s" ] || { echo "FAIL $id: empty conversion" >&2; return 1; }

    cat > "dock/rxdock/$id.json" <<JSON
{
  "media-type": "application/vnd.rxdock.parameters",
  "title": "$id",
  "version": "0.1.0",
  "sections": ["receptor", "mapper", "cavity"],
  "receptor": { "topology-file": "$pdb.mol2", "coordinate-file": "$pdb.mol2" },
  "mapper": {
    "site-mapper": "LigandSiteMapper",
    "reference-molecule": "$id.sd",
    "region-radius": $RADIUS,
    "small-sphere-radius": 1.0,
    "minimum-cavity-volume": 100,
    "maximum-cavities": 1,
    "grid-step": 0.5
  },
  "cavity": { "scoring-function": "CavityGridSF", "weight": 1.0 }
}
JSON

    # Guard, run once. Without the patched charge table the ONLY formal
    # charges in the receptor are the K+ ions at +1 each, so a quadruplex that
    # should be around -40 is handed to RxDock at +4 and repels exactly the
    # cationic ligands this benchmark is made of. It docks, it scores, it is
    # wrong. Measured on 1L1H: 8 assignments unpatched, 96 patched.
    if [ ! -f dock/rxdock/.charges_ok ]; then
        n=$( cd dock/rxdock && rxcmd -v 1 cavity-search -r "$id.json" 2>&1 |
             grep -c "group charge" || true )
        if [ "$n" -lt 10 ]; then
            echo "FAIL: only $n formal charges on $pdb -- RBT_ROOT or the" >&2
            echo "      patched ionic-atom-charges.json is not being read." >&2
            return 1
        fi
        echo "charge check: $n formal charges assigned on $pdb" >&2
        : > dock/rxdock/.charges_ok
    fi

    # Both commands run from dock/rxdock, because the JSON names the mol2 and
    # the reference .sd relatively and RxDock resolves them against the
    # working directory, not against the parameter file.
    ( cd dock/rxdock
      rxcmd cavity-search -r "$id.json" -W >/dev/null
      rxcmd dock -i "$root/prep/lig_v2000/$id.sdf" -o "$root/out/rxdock/$id.sd" \
                 -r "$id.json" -p dock.json -n "$N" -s "$SEED" >/dev/null 2>&1
    ) || true    # set -e would abort here on the segfault, before the retry

    # RxDock 0.1.0 segfaults inside MdlFileSource::Parse() on 12 of the 210
    # ligands. It is not size and not charge -- an 80-heavy-atom ligand parses
    # and a 52-atom one crashes, and one of the twelve is neutral. Whatever
    # the parser trips on, a round trip through MOL2 and back launders it, and
    # the molecule survives intact: 2HRI_POH_A26 comes back 52 heavy atoms,
    # 40 hydrogens, +6, identical to what went in.
    if [ ! -s "out/rxdock/$id.sd" ]; then
        rt="dock/rxdock/$id.rt.sdf"
        obabel "prep/lig_v2000/$id.sdf" -omol2 -O "dock/rxdock/$id.rt.mol2" \
               >/dev/null 2>&1
        obabel "dock/rxdock/$id.rt.mol2" -osdf -O "$rt" >/dev/null 2>&1
        ( cd dock/rxdock
          rxcmd dock -i "$root/$rt" -o "$root/out/rxdock/$id.sd" \
                     -r "$id.json" -p dock.json -n "$N" -s "$SEED" \
                     >/dev/null 2>&1
        ) || true
        [ -s "out/rxdock/$id.sd" ] && echo "$id recovered by round trip" >&2 || true
    fi
    echo "$id done" >&2
}

if [ "${1:-}" = "--one" ]; then shift; one "$@"; exit $?; fi

# The charge guard must pass before anything runs in parallel, or 24 workers
# race to write the same flag and each decides for itself.
first=$(awk -F'\t' 'NR==2 {sub(/\.pdb$/, "", $11); print $11, $1, $11".pdb"}' \
        dock/instances.tsv)
# shellcheck disable=SC2086
"$0" --one $first || exit 1

awk -F'\t' 'NR>2 {sub(/\.pdb$/, "", $11); print $11, $1, $11".pdb"}' \
    dock/instances.tsv |
    xargs -P "${JOBS:-1}" -n 3 "$0" --one || true
# xargs exits 123 if any child failed. Under set -eu that killed this
# script before the count below, and the caller then saw a non-zero exit
# and skipped every later arm. The count is the honest report; a failed
# instance shows up as a missing .sd, not as a dead run.
echo "rxdock: $(ls out/rxdock/*.sd 2>/dev/null | wc -l) of 210" >&2
