#!/bin/sh
# Put replicate 1 back on the canonical paths that score_poses.py reads, and
# give every other pass a name that says which pass it is. After this the bare
# name is always replicate 1, and _rep2 / _rep3 are the repeats -- so nobody
# has to remember that `out/smina` happened to hold pass 3.
#
# Renames only, same volume, reversible. Run from anywhere.
set -eu
cd "$(dirname "$0")/.."

mv_once() {   # mv_once FROM TO -- refuse to overwrite, skip if already done
    [ -d "$1" ] || { echo "  skip (no $1)"; return 0; }
    [ -e "$2" ] && { echo "ABORT: $2 already exists" >&2; exit 1; }
    mv "$1" "$2"
    echo "  $1 -> $2"
}

# Smina: bare name currently holds pass 3.
for a in smina vinardo smina_tight vinardo_tight; do
    mv_once "out/$a" "out/${a}_rep3"
    mv_once "out/${a}_rep1" "out/$a"
done

# Glide: bare name currently holds replicate 2. The .in job files live inside
# the arm directory, so they travel with it and both copies keep a full set.
for a in dock_sp dock_sp_na dock_xp dock_xp_na; do
    mv_once "glide/$a" "glide/${a}_rep2"
    mv_once "glide/${a}_rep1" "glide/$a"
done

mv_once "out/rxdock" "out/rxdock_rep2"
mv_once "out/rxdock_rep1" "out/rxdock"
