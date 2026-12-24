#!/bin/sh
# Append one timestamped row to MASTERLOG.md's table.
#
# The row has to land at the END of the table, not before the prose that
# follows it: a blank line terminates a markdown table, so inserting ahead of
# the next heading splits the table in two. The first attempt did exactly
# that. Anchor on the last line that starts with "|" instead.
#
#   sh dock/mlog.sh "replicate 3 complete, 816 files"
set -eu
cd "$(dirname "$0")/.."
[ $# -eq 1 ] || { echo "usage: $0 \"<what happened>\"" >&2; exit 1; }
when=$(date "+%-d %b %H:%M")
last=$(grep -n "^|" MASTERLOG.md | tail -1 | cut -d: -f1)
[ -n "$last" ] || { echo "MASTERLOG.md: no table found" >&2; exit 1; }
awk -v n="$last" -v row="| $when | $1 |  |" 'NR==n{print; print row; next} {print}' \
    MASTERLOG.md > MASTERLOG.md.tmp
mv MASTERLOG.md.tmp MASTERLOG.md
echo "logged: $when  $1" >&2
