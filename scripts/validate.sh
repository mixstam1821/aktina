#!/bin/sh
# Compare aktina with ground stations for some days: download, run, tables, interactive page.
#   ./validate.sh 2026-07-10 2026-07-12                 seven stations in the USA, no BSRN account needed
#   ./validate.sh 2026-07-10 2026-07-12 BSRN_USER       also Europe and the Mediterranean
set -e
cd "$(dirname "$0")"
[ $# -ge 2 ] || { sed -n '2,4s/^# *//p' "$0"; exit 1; }
[ -x venv/bin/python ] || { echo "Run ../setup.sh first."; exit 1; }
folder="bsrn_$(echo "$1" | tr -d -)_$(echo "$2" | tr -d -)"
venv/bin/python download_bsrn.py --time_range "$1" "$2" ${3:+--bsrn_user "$3"}
venv/bin/python compare_bsrn.py --input "$folder"
venv/bin/python report_bsrn.py --input "$folder" --output "$folder/report"
