#!/bin/sh
# Append one timestamped row to MASTERLOG.md's table.
#
# The row has to land at the END of the Docking table, not before the prose
# that follows it: a blank line terminates a markdown table, so inserting
# ahead of the next heading splits the table in two. The first attempt did
# exactly that, so this anchored on the last line starting with "|" instead --
# which broke the moment MASTERLOG.md grew a second and third table, because
# the last such line then sat in the limitations table and run rows would have
# been filed as limitations. Anchor on an explicit marker, which cannot drift.
#
#   sh dock/mlog.sh "replicate 3 complete, 816 files"
#   sh dock/mlog.sh "what happened" "the outcome"
set -eu
cd "$(dirname "$0")/.."
case $# in
  1) out="" ;;
  2) out="$2" ;;
  *) echo "usage: $0 \"<what happened>\" [\"<outcome>\"]" >&2; exit 1 ;;
esac
when=$(date "+%-d %b %H:%M")
mark=$(grep -n "^<!-- mlog:" MASTERLOG.md | head -1 | cut -d: -f1)
[ -n "$mark" ] || { echo "MASTERLOG.md: insertion marker missing" >&2; exit 1; }
awk -v n="$mark" -v row="| $when | $1 | $out |" \
    'NR==n{print row; print; next} {print}' \
    MASTERLOG.md > MASTERLOG.md.tmp
mv MASTERLOG.md.tmp MASTERLOG.md
echo "logged: $when  $1" >&2
