#!/bin/bash
# 01_download_clinvar.sh — annual December snapshots 2015-2025 + June 2026.
# Streams each compressed release and keeps only rows for the 15 HRD panel genes.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
mkdir -p data

GENES="BRCA1|BRCA2|PALB2|ATM|CHEK2|RAD51C|RAD51D|BARD1|BRIP1|NBN|RAD51B|RAD54L|CDK12|FANCL|PPP2R2A"
TAB=$(printf '\t')
BASE="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive"

fetch () {
  local out="$1" url="$2"
  if [ -s "data/$out" ]; then echo "skip $out ($(wc -l < "data/$out") rows)"; return 0; fi
  echo "downloading $out ..."
  if ! curl -fsS --max-time 900 -o data/_tmp.gz "$url"; then
    echo "  FAIL: $url"; rm -f data/_tmp.gz; return 1; fi
  gunzip -c data/_tmp.gz 2>/dev/null \
    | grep -aE "^#?AlleleID|${TAB}(${GENES})(${TAB}|;)" > "data/$out"
  rm -f data/_tmp.gz
  echo "  $out -> $(wc -l < "data/$out") rows"
}

for y in 2015 2016 2017 2018 2019 2020 2021 2022 2023 2024; do
  fetch "vs_${y}.tsv" "${BASE}/${y}/variant_summary_${y}-12.txt.gz"
done
fetch "vs_2025.tsv"    "${BASE}/variant_summary_2025-12.txt.gz"
fetch "vs_2026-06.tsv" "${BASE}/variant_summary_2026-06.txt.gz"

echo ""; echo "Annual snapshots:"; ls -lh data/vs_*.tsv 2>/dev/null | awk '{print $5"\t"$9}'
echo "Note: Dec 2014 intentionally absent (HTTP 404; Deviation D1)."
