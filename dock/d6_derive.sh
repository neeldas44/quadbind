#!/bin/sh
# Derive the GB/SA arm from a finished grid run, instead of re-docking.
#
#   d6_derive.sh <finished-grid-dir> <output-dir>
#
# The GB/SA arm is a RESCORE: it re-ranks the grid arm's ten poses rigidly
# (see dock/d6_run.sh, "GB/SA arm"). Running it through d6_run.sh repeats the
# whole grid dock first -- 497 s on average, 4.8 h over 210 instances -- to
# reproduce poses the grid arm has already written. The dock is deterministic
# (simplex_random_seed 0), so that work is redundant by construction.
#
# This performs ONLY the rescore, from the finished run's own dock.in,
# rec_d6.mol2 and out_scored.mol2. The sed block below is copied verbatim from
# d6_run.sh so the two cannot drift; if that block changes, change it here too.
set -u
SRC="${1:?finished grid dir}"; OUT="${2:?output dir}"
Q=${QUADBIND:-/mnt/d/Kushi/quadbind}
B=${DOCK6BIN:-/home/suhotra/dock6src/repo/bin}
PATH=${QUADBIND_ENV:-/home/suhotra/opt/mamba/envs/quadbind/bin}:$PATH
export PATH

for f in dock.in rec_d6.mol2 out_scored.mol2; do
    [ -s "$SRC/$f" ] || { echo "$(basename "$SRC"): no $f in the grid run" >&2; exit 2; }
done
rm -rf "$OUT"; mkdir -p "$OUT" || exit 2
cp "$SRC/dock.in" "$SRC/rec_d6.mol2" "$SRC/out_scored.mol2" "$OUT/" || exit 2
cd "$OUT" || exit 2

# dock6 APPENDS every parameter it had to prompt for back into the input
# file, with NO value: a finished dock.in carries five such lines
# (pruning_orient_score_cutoff, grid_lig_efficiency,
# minimize_flexible_growth_ramp, simplex_final_min, score_threshold).
# The grid dock tolerates them -- it prompts, reads EOF from </dev/null and
# takes the documented default -- but the GB/SA path aborts on one:
# terminate called ... std::out_of_range
# basic_string::substr: __pos (18446744073709551615) > size (0)
# which is substr on an empty value. So drop valueless lines when building
# resc.in. dock6 then prompts for them again and takes the SAME defaults,
# so this changes no score; it only stops the abort. The template this
# file writes has no valueless line -- these are dock6's own additions.
awk 'NF>1' dock.in > dock.clean.in
sed -e 's|^conformer_search_type .*|conformer_search_type                  rigid|' \
    -e 's|^ligand_atom_file .*|ligand_atom_file                       out_scored.mol2|' \
    -e 's|^orient_ligand .*|orient_ligand                          no|' \
    -e 's|^minimize_ligand .*|minimize_ligand                        no|' \
    -e 's|^use_internal_energy .*|use_internal_energy                    no|' \
    -e 's|^grid_score_primary .*|grid_score_primary                     no|' \
    -e 's|^cluster_conformations .*|cluster_conformations                  no|' \
    -e 's|^ligand_outfile_prefix .*|ligand_outfile_prefix                  resc|' \
    dock.clean.in > resc.in
cat >> resc.in <<'GB'
gbsa_hawkins_score_primary             yes
gbsa_hawkins_score_rec_filename        rec_d6.mol2
gbsa_hawkins_score_solvent_dielectric  78.5
gbsa_hawkins_use_salt_screen           no
gbsa_hawkins_score_gb_offset           0.09
gbsa_hawkins_score_cont_vdw_and_es     yes
gbsa_hawkins_score_vdw_att_exp         6
gbsa_hawkins_score_vdw_rep_exp         12
simplex_final_min                      no
GB
grep -q '@' resc.in && { echo "$(basename "$SRC"): unsubstituted placeholder" >&2; exit 8; }

# The grid poses are moved out of the way BEFORE dock6 runs. If anything
# below fails, the output directory is removed. Both matter: a failed
# derivation that leaves out_scored.mol2 behind leaves a byte-identical copy
# of the GRID pose file sitting where a GB/SA result belongs, which
# d6_all.sh's skip guard then treats as done and the scorer reads as a GB/SA
# arm. Four instances did exactly that before this guard existed, and because
# best-of-10 is identical between the arms by construction, only top-1 would
# have been wrong -- silently.
mv out_scored.mol2 grid_poses.mol2 || { rm -rf "$OUT"; exit 2; }
sed -i 's|^ligand_atom_file .*|ligand_atom_file                       grid_poses.mol2|' resc.in

"$B/dock6" -i resc.in </dev/null >resc.log 2>&1
[ -s resc_scored.mol2 ] || { echo "$(basename "$SRC"): GB/SA rescore produced nothing (empty output)" >&2; rm -rf "$OUT"; exit 10; }
# dock6 writes rescored poses in INPUT order, so this re-rank is what makes
# top-1 mean "the pose GB/SA chose" rather than the grid arm's.
python3 "$Q/d6_rescore.py" resc_scored.mol2 out_scored.mol2 >/dev/null \
    || { echo "$(basename "$SRC"): re-rank failed" >&2; rm -rf "$OUT"; exit 11; }
# A GB/SA result that carries no GB/SA score is not a GB/SA result.
grep -q 'Hawkins_GBSA_Score' out_scored.mol2 \
    || { echo "$(basename "$SRC"): no GB/SA score in the output" >&2; rm -rf "$OUT"; exit 12; }
cp "$SRC/site.txt" . 2>/dev/null || true
exit 0
