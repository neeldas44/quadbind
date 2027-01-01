#!/bin/sh
# The quality gate. Everything the paper asserts is re-derived from the
# tables and compared with the documents; nothing here trusts prose.
#
#   sh dock/gate.sh
#
# Run it from the repository root, inside the quadbind environment. It is
# the check to run before any commit that touches a number.
cd "$(dirname "$0")/.." || exit 2

echo "=== supplementary tables ==="
# regenerated from the data before anything checks them
python3 explainer.py >/dev/null
python3 supp_tables.py | sed 's/^/  /'
echo "=== verify_doc ==="
python3 verify_doc.py 2>&1 | grep -E 'figures|MISMATCH'
echo "=== gate audit ==="
# A check only guards a figure if a WRONG value makes it fail. Two checks in
# this project passed for the wrong reason; this re-runs each one with its
# numbers corrupted and reports any that survive.
python3 gate_audit.py | sed 's/^/  /'
echo "=== flags ==="
python3 flags.py --check 2>&1 | tail -2
echo "=== references ==="
python3 refs_check.py 2>&1 | tail -1
echo "  (refs_verify.py resolves every DOI against Crossref; needs network)"
echo "=== second round ==="
if [ -f round2_summary.tsv ]; then
  python3 -c "import round2;d=round2.read_summary();print('  headline D %s points, 95%% CI %s to %s'%(d['headline_all_d'],d['headline_all_lo'],d['headline_all_hi']));print('  reversals: %s validated rows, exact baseline %s%%, p %s'%(d['rev_valid_n'],d['rev_valid_pool_exact'],d['rev_valid_p_flip']))"
else
  echo "  round2_summary.tsv missing -- run python3 round2.py"
fi
echo "=== third round ==="
if [ -f round3_summary.tsv ]; then
  python3 -c "import round3;d=round3.read_summary();print('  headline D on the %s instances every arm answered: %s points, CI %s to %s'%(d['common_n'],d['headline_common_d'],d['headline_common_lo'],d['headline_common_hi']));print('  unanswered counted as failures: %s points, CI %s to %s'%(d['headline_filled_d'],d['headline_filled_lo'],d['headline_filled_hi']));print('  strict reversals on a matched null: %s of %s, expected %s%%, p %s'%(d['strict_matched_hits'],d['strict_matched_n'],d['strict_matched_expected'],d['strict_matched_p']))"
else
  echo "  round3_summary.tsv missing -- run python3 round3.py"
fi
echo "=== pose re-ranking (exploratory) ==="
if [ -f rerank_summary.tsv ]; then
  python3 -c "import rerank;d=rerank.read_summary();print('  Glide XP top-1 %s%%->%s%%, gain %s (%s to %s), sign-flip p %s, Holm over %s arms %s'%(d['xp_base'],d['xp_cv'],d['xp_gain'],d['xp_lo'],d['xp_hi'],d['xp_p'],d['family_n'],d['xp_holm']));print('  XP score within pools AUC %s (%s-%s); its interaction energy %s (%s-%s)'%(d['auc_r_i_docking_score'],d['auc_r_i_docking_score_lo'],d['auc_r_i_docking_score_hi'],d['auc_r_i_glide_energy'],d['auc_r_i_glide_energy_lo'],d['auc_r_i_glide_energy_hi']));print('  negative: contact count gain %s (%s to %s) p %s; symmetry rho %s (%s to %s)'%(d['contact_gain'],d['contact_lo'],d['contact_hi'],d['contact_p'],d['sym_rho_auc'],d['sym_rho_auc_lo'],d['sym_rho_auc_hi']))"
else
  echo "  rerank_summary.tsv missing -- run python3 rerank.py"
fi
echo "=== sensitivity ==="
if [ -f sensitivity_summary.tsv ]; then
  python3 -c "import sensitivity;d=sensitivity.read_summary();print('  pose count: Vina %s%%->%s%% (+%s, CI %s to %s), Vinardo %s%%->%s%% (+%s, CI %s to %s)'%(d['vina_at10_best'],d['vina_at100_best'],d['vina_gain_obs'],d['vina_gain_lo'],d['vina_gain_hi'],d['vinardo_at10_best'],d['vinardo_at100_best'],d['vinardo_gain_obs'],d['vinardo_gain_lo'],d['vinardo_gain_hi']));print('  deep poses %s, closest contact %s A, none below 2.0'%(int(d['vina_deep_n'])+int(d['vinardo_deep_n']),min(d['vina_deep_min_contact'],d['vinardo_deep_min_contact'])));print('  preparation: largest shift %.1f points'%max(abs(float(d['%s_%s_paired_var_%s'%(a,v,m)])-float(d['%s_%s_paired_main_%s'%(a,v,m)])) for a in ('vina','vinardo') for v in ('noion','ph74') for m in ('top1','best')))"
else
  echo "  sensitivity_summary.tsv missing -- run python3 sensitivity.py"
fi
echo "=== manuscript files ==="
# The two manuscript .docx are built from the one PAPER.md and checked
# against it and against each other; a figure or caption cannot differ
# between them. The supplementary is built from SUPPLEMENTARY.md alongside.
python3 md2docx.py 2>&1 | grep wrote
python3 docx_qc.py 2>&1 | tail -3
echo "=== self-tests ==="
# these run their checks on import and exit non-zero on failure
for m in pose_bonds d6_names frame_audit; do
  if python3 "$m.py" >/dev/null 2>&1; then echo "  $m ok"; else echo "  $m FAILED"; fi
done
for m in d6_rescore d6_clustercmp mksurf dock6_mol2 figures flips svg2pdf \
          sensitivity gate_audit supp_tables cluster_sensitivity \
         structfig stats_audit bio_audit topology round2 round3 explainer \
         rerank \
         refs_check \
         refs_verify \
         md2docx; do
  if python3 "$m.py" --self-test >/dev/null 2>&1; then echo "  $m ok"; else echo "  $m FAILED"; fi
done
