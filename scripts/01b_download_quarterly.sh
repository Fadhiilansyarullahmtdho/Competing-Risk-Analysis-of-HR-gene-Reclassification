#!/bin/bash
# 01b_download_quarterly.sh — quarterly snapshots (Mar/Jun/Sep/Dec) for SA7.
# ClinVar archives are monthly; we take the first available month of each quarter.
# Quarterly files for years 2019-2025 are placed in data/quarterly/.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
mkdir -p data/quarterly

GENES="BRCA1|BRCA2|PALB2|ATM|CHEK2|RAD51C|RAD51D|BARD1|BRIP1|NBN|RAD51B|RAD54L|CDK12|FANCL|PPP2R2A"
TAB=$(printf '\t')
BASE="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive"

fetch () {
  local out="$1" url="$2"
  if [ -s "data/quarterly/$out" ]; then echo "skip $out"; return 0; fi
  if ! curl -fsS --max-time 900 -o data/quarterly/_tmp.gz "$url"; then
    echo "  miss: $url"; rm -f data/quarterly/_tmp.gz; return 1; fi
  gunzip -c data/quarterly/_tmp.gz 2>/dev/null \
    | grep -aE "^#?AlleleID|${TAB}(${GENES})(${TAB}|;)" > "data/quarterly/$out"
  rm -f data/quarterly/_tmp.gz
  echo "  $out -> $(wc -l < "data/quarterly/$out") rows"
}

# Years 2019-2024 are in year subdirectories; 2025+ in archive root.
for y in 2019 2020 2021 2022 2023 2024; do
  for m in 03 06 09 12; do
    fetch "vs_${y}-${m}.tsv" "${BASE}/${y}/variant_summary_${y}-${m}.txt.gz"
  done
done
for m in 03 06 09 12; do
  fetch "vs_2025-${m}.tsv" "${BASE}/variant_summary_2025-${m}.txt.gz"
done

echo ""; echo "Quarterly snapshots downloaded for SA7 (interval-censoring sensitivity)."
