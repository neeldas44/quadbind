#!/bin/sh
# The quality gate. Everything the paper asserts is re-derived from the
# tables and compared with the documents; nothing here trusts prose.
#
#   sh dock/gate.sh
#
# Run it from the repository root, inside the quadbind environment. It is
# the check to run before any commit that touches a number.
cd "$(dirname "$0")/.." || exit 2

echo "=== verify_doc ==="
python3 verify_doc.py 2>&1 | grep -E 'figures|MISMATCH'
echo "=== flags ==="
python3 flags.py --check 2>&1 | tail -2
echo "=== references ==="
python3 refs_check.py 2>&1 | tail -1
echo "  (refs_verify.py resolves every DOI against Crossref; needs network)"
echo "=== manuscript files ==="
# The two .docx are built from the one PAPER.md and checked against it and
# against each other; a figure or caption cannot differ between them.
python3 md2docx.py 2>&1 | grep wrote
python3 docx_qc.py 2>&1 | tail -3
echo "=== self-tests ==="
# these run their checks on import and exit non-zero on failure
for m in pose_bonds d6_names frame_audit; do
  if python3 "$m.py" >/dev/null 2>&1; then echo "  $m ok"; else echo "  $m FAILED"; fi
done
for m in d6_rescore d6_clustercmp mksurf dock6_mol2 figures flips svg2pdf \
         structfig stats_audit bio_audit topology refs_check refs_verify \
         md2docx; do
  if python3 "$m.py" --self-test >/dev/null 2>&1; then echo "  $m ok"; else echo "  $m FAILED"; fi
done
