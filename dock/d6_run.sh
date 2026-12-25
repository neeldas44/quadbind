#!/bin/sh
# Dock one instance with DOCK 6.
#   Usage: d6_run.sh <instance> <charge-model> <outdir> [arm]
#   arm: grid (default) = grid score only
#        gbsa           = grid poses, then re-ranked by Hawkins GB/SA
#
# The GB/SA arm exists because Dickerhoff et al. got their best result that way
# (top-1 37.5% -> 50% on eight complexes) and it is the intervention this
# study's sampling-versus-scoring result predicts should work: it rescores an
# unchanged pose set.
#
# It has to run as the PRIMARY score, which is not what was intended. DOCK
# 6.13.1 has the secondary-score hook commented out in its own source --
# score_solvent.cpp:1269 reads
#     //tmp = parm.query_param("gbsa_hawkins_score_secondary", "no", "yes no");
# and the Zou equivalent at line 252 is commented out too -- so setting
# gbsa_hawkins_score_secondary does nothing at all. A test run accepted the
# parameter, printed "Hawkins GB/SA Score Parameters", then reported
# "parameter gbsa_hawkins_score_secondary has not been used" and scored by
# Grid_Score alone. gbsa_hawkins_score_primary at line 1255 IS live.
#
# So this arm RESCORES: it re-ranks the grid arm's ten poses rigidly
# (conformer_search_type rigid, orient_ligand no, minimize_ligand no). An
# earlier revision of this header claimed the opposite -- that GB/SA drives
# the search and the minimisation -- and instructed that the paper describe it
# that way. That described the primary-search attempt, which was ABANDONED
# (8208 s, zero poses, "Could not complete growth"); it was never what this
# script does. Methods must say "rescoring", or it states something false.
#
# Because the pose set is unchanged, best-of-10 is identical to the grid arm
# BY CONSTRUCTION and only top-1 carries information. Note also that
# Dickerhoff et al.'s GB/SA figure is therefore NOT directly comparable: a
# rescore is a weaker intervention than scoring the search itself.
#
# It uses gbsa_hawkins, which reads the receptor mol2
# directly. The older nchemgrid_GB/SA route is NOT used: its nucleic-acid
# charge table (na.table.ambcrg) carries 1984 united-atom charges, names
# residues ADE/GUA/CYT/THY rather than DA/DG/DC/DT, and has no potassium entry
# at all -- so it cannot charge an all-atom quadruplex with a channel K+.
#
# Every stage runs in its own clean directory because sphgen leaves temp files
# (temp1.ms, temp3.atc) that silently corrupt a subsequent run in the same
# place -- that cost an hour of confusion, with sphgen reporting zero spheres
# for parameters that had just worked.
#
# Site definition matches every other arm in this study: spheres are selected
# within 10 A of the reference ligand, so the search volume is centred on the
# same place Glide's grid and RxDock's cavity are.
set -u
INST="$1"; CHG="$2"; OUT="$3"; ARM="${4:-grid}"
case "$ARM" in grid|gbsa) ;; *) echo "unknown arm: $ARM" >&2; exit 2 ;; esac
PDB=$(echo "$INST" | cut -d_ -f1)
Q=${QUADBIND:-/mnt/d/Kushi/quadbind}
CLUSTER_RMSD=${CLUSTER_RMSD:-1.0}
B=${DOCK6BIN:-/home/suhotra/dock6src/repo/bin}
P=${DOCK6PARM:-/home/suhotra/dock6src/repo/parameters}
# Set PATH here rather than trusting the caller. Every direct invocation that
# forgot it has failed at the obabel step with "could not read the reference
# pose", which reads like a bad input file and is not one.
PATH=${QUADBIND_ENV:-/home/suhotra/opt/mamba/envs/quadbind/bin}:$PATH
export PATH
for t in obabel python3; do
    command -v "$t" >/dev/null || { echo "$INST: FATAL $t not on PATH" >&2; exit 2; }
done

rec="$Q/prep/rec/$PDB.pdb"
lig="$Q/prep/lig/$INST.mol2"
# The SITE must be defined by the DEPOSITED pose, not the prepared ligand.
# prep/lig holds LigPrep output, which for 92 of 210 instances (44%) is
# centred on the origin rather than the crystal frame -- up to 231 A from its
# own receptor. Selecting spheres around that file picked a site at random:
# it is why 44% of instances reported zero spheres within 10 A, and why the
# few that "worked" were ones whose receptor happens to sit near the origin.
# prep/ref is the deposited ligand, in frame, and is what every other arm's
# site is built from.
ref="$Q/prep/ref/$INST.sdf"
for f in "$rec" "$lig" "$ref"; do
    [ -f "$f" ] || { echo "$INST: missing $f" >&2; exit 2; }
done

rm -rf "$OUT"; mkdir -p "$OUT" || exit 2
cd "$OUT" || exit 2

# 1. surface and spheres
python3 "$Q/mksurf.py" "$rec" rec.ms >/dev/null 2>&1 || { echo "$INST: surface failed" >&2; exit 3; }
printf 'rec.ms\nR\nX\n0.0\n5.0\n1.4\nrec.sph\n' > INSPH
"$B/sphgen" </dev/null >sphgen.log 2>&1
[ -s rec.sph ] || { echo "$INST: sphgen produced no spheres" >&2; exit 4; }

# 2. spheres near the reference ligand. sphere_selector reads mol2, and
# prep/ref is V3000 SDF, so convert first.
obabel "$ref" -O ref.mol2 >/dev/null 2>&1
[ -s ref.mol2 ] || { echo "$INST: could not read the reference pose" >&2; exit 4; }
"$B/sphere_selector" rec.sph ref.mol2 10.0 </dev/null >/dev/null 2>&1
NSPH=$(grep -c '^ *[0-9]' selected_spheres.sph 2>/dev/null)
case "$NSPH" in '' | *[!0-9]*) NSPH=0 ;; esac
echo "$INST spheres=$NSPH" > site.txt
# Anchor-and-grow has nothing to orient against below a handful of spheres.
[ "$NSPH" -ge 5 ] || { echo "$INST: only $NSPH spheres within 10A" >&2; exit 5; }

# 3. box
printf 'Y\n8.0\nselected_spheres.sph\n1\nbox.pdb\n' > box.in
"$B/showbox" < box.in >/dev/null 2>&1
[ -s box.pdb ] || { echo "$INST: showbox failed" >&2; exit 6; }

# 4. charges, then into DOCK's own mol2 dialect
obabel "$rec" -O r0.mol2 --partialcharge "$CHG" --title rec >/dev/null 2>&1
obabel "$lig" -O l0.mol2 --partialcharge "$CHG" --title lig >/dev/null 2>&1
[ -s r0.mol2 ] || { echo "$INST: $CHG charges failed on receptor" >&2; exit 7; }
[ -s l0.mol2 ] || { echo "$INST: $CHG charges failed on ligand" >&2; exit 7; }
# openbabel renames an atom whose mol2 TYPE is the unparameterised "1" -- the
# six ruthenium-coordinating nitrogens of 5LS8 come back as H1..H6. For those
# atoms the NAME is the only remaining carrier of the element, so DOCK 6 then
# docks six nitrogens as hydrogens and the pose can never match its reference.
# Seven instances were affected (5LS8 x6, 5MVB_AUZ_A103) and every one scored
# inf. Restore the names before DOCK 6 sees the file.
python3 "$Q/d6_names.py" "$lig" l0.mol2 >/dev/null || exit 7
python3 "$Q/dock6_mol2.py" r0.mol2 rec_d6.mol2 rec >/dev/null || exit 7
python3 "$Q/dock6_mol2.py" l0.mol2 lig_d6.mol2 lig >/dev/null || exit 7

# 5. grids
sed "s|@PARM@|$P|" > grid.in <<'GRID'
compute_grids                  yes
grid_spacing                   0.3
output_molecule                no
contact_score                  no
energy_score                   yes
energy_cutoff_distance         9999
atom_model                     a
attractive_exponent            6
repulsive_exponent             12
distance_dielectric            yes
dielectric_factor              4
allow_non_integral_charges     yes
bump_filter                    yes
bump_overlap                   0.75
receptor_file                  rec_d6.mol2
box_file                       box.pdb
vdw_definition_file            @PARM@/vdw_AMBER_parm99.defn
score_grid_prefix              grid
GRID
"$B/grid" -i grid.in </dev/null >grid.log 2>&1
[ -s grid.nrg ] || { echo "$INST: grid failed" >&2; exit 8; }

# 6. dock. Ten final poses, to match every other arm in the study.
sed "s|@PARM@|$P|" > dock.in <<'DOCK'
conformer_search_type                  flex
write_fragment_libraries               no
user_specified_anchor                  no
limit_max_anchors                      no
min_anchor_size                        5
pruning_use_clustering                 yes
pruning_max_orients                    1000
pruning_clustering_cutoff              100
pruning_conformer_score_cutoff         100.0
pruning_conformer_score_scaling_factor 1.0
use_clash_overlap                      no
write_growth_tree                      no
use_internal_energy                    yes
internal_energy_rep_exp                12
internal_energy_cutoff                 100.0
ligand_atom_file                       lig_d6.mol2
limit_max_ligands                      no
skip_molecule                          no
read_mol_solvation                     no
calculate_rmsd                         no
use_database_filter                    no
orient_ligand                          yes
automated_matching                     yes
receptor_site_file                     selected_spheres.sph
max_orientations                       1000
critical_points                        no
chemical_matching                      no
use_ligand_spheres                     no
bump_filter                            no
score_molecules                        yes
contact_score_primary                  no
grid_score_primary                     yes
grid_score_rep_rad_scale               1
grid_score_vdw_scale                   1
grid_score_es_scale                    1
grid_score_grid_prefix                 grid
multigrid_score_secondary              no
dock3.5_score_secondary                no
continuous_score_secondary             no
footprint_similarity_score_secondary   no
pharmacophore_score_secondary          no
descriptor_score_secondary             no
gbsa_zou_score_secondary               no
gbsa_hawkins_score_secondary           no
SASA_score_secondary                   no
amber_score_secondary                  no
minimize_ligand                        yes
minimize_anchor                        yes
minimize_flexible_growth               yes
use_advanced_simplex_parameters        no
simplex_max_cycles                     1
simplex_score_converge                 0.1
simplex_cycle_converge                 1.0
simplex_trans_step                     1.0
simplex_rot_step                       0.1
simplex_tors_step                      10.0
simplex_anchor_max_iterations          500
simplex_grow_max_iterations            500
simplex_grow_tors_premin_iterations    0
simplex_random_seed                    0
simplex_restraint_min                  no
atom_model                             all
vdw_defn_file                          @PARM@/vdw_AMBER_parm99.defn
flex_defn_file                         @PARM@/flex.defn
flex_drive_file                        @PARM@/flex_drive.tbl
ligand_outfile_prefix                  out
write_mol_solvation                    no
write_orientations                     no
num_final_scored_poses                 10
write_conformations                    yes
cluster_conformations                  yes
num_preclustered_conformers            1000
cluster_rmsd_threshold                 @CLUS@
rank_ligands                           no
DOCK
sed -i "s|@CLUS@|$CLUSTER_RMSD|" dock.in
grep -q '@' dock.in && { echo "$INST: unsubstituted placeholder in dock.in" >&2; exit 8; }
"$B/dock6" -i dock.in </dev/null >dock.log 2>&1
[ -s out_scored.mol2 ] || { echo "$INST: dock6 produced no poses" >&2; exit 9; }

# GB/SA arm: rescore the SAME ten poses rigidly, then re-rank by GB/SA.
#
# This is a rescoring arm, not a second search. Running GB/SA as the primary
# score was tried and abandoned: on this instance it ran for 8208 s -- two
# hours seventeen -- and ended in "ERROR: Could not complete growth", because
# a continuous Generalized Born evaluation is far too slow to drive
# anchor-and-grow. Rigid rescoring of ten fixed poses takes 2 s.
#
# Consequence to keep in mind when reading the result: the ten poses are the
# grid arm's ten, so best-of-10 is identical BY CONSTRUCTION and only top-1
# carries information. That is precisely the sampling-versus-scoring test --
# can a better function pick the right pose out of an unchanged sample.
if [ "$ARM" = gbsa ]; then
    # dock6 APPENDS every parameter it had to prompt for back into the input
    # file, with NO value: a finished dock.in carries five such lines
    # (pruning_orient_score_cutoff, grid_lig_efficiency,
    # minimize_flexible_growth_ramp, simplex_final_min, score_threshold).
    # The grid dock tolerates them -- it prompts, reads EOF from </dev/null and
    # takes the documented default -- but the GB/SA path aborts on one:
    #     terminate called ... std::out_of_range
    #     basic_string::substr: __pos (18446744073709551615) > size (0)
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
    "$B/dock6" -i resc.in </dev/null >resc.log 2>&1
    [ -s resc_scored.mol2 ] || { echo "$INST: GB/SA rescore produced nothing" >&2; exit 10; }
    # dock6 writes rescored poses in INPUT order, so this re-rank is what
    # makes top-1 mean "the pose GB/SA chose" rather than the grid arm's.
    python3 "$Q/d6_rescore.py" resc_scored.mol2 out_scored.mol2 >/dev/null \
        || { echo "$INST: GB/SA re-rank failed" >&2; exit 10; }
fi
echo "$INST ok arm=$ARM spheres=$NSPH poses=$(grep -c '@<TRIPOS>MOLECULE' out_scored.mol2)"
# The grids are large and reproducible from the inputs; keep the poses only.
# KEEP_GRID=1 retains them so a parameter sweep can re-dock against the very
# same grid instead of rebuilding a nominally identical one.
[ "${KEEP_GRID:-0}" = 1 ] || rm -f grid.nrg grid.bmp rec.ms
