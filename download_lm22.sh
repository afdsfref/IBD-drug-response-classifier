#!/usr/bin/env bash
set -u
cd "$(dirname "$0")/.." || exit 1
mkdir -p data
urls=(
  "https://raw.githubusercontent.com/icbi-lab/immunedeconv/main/inst/extdata/Cibersort_LM22.txt"
  "https://raw.githubusercontent.com/StevenChenKang/CIBERSORT/master/LM22.txt"
  "https://raw.githubusercontent.com/arianeschwartz/cibersort/master/LM22.txt"
)
for u in "${urls[@]}"; do
  echo "try: $u"
  if curl -sL --max-time 30 -o data/lm22.tmp "$u" && grep -qi 'Gene' data/lm22.tmp; then
    mv data/lm22.tmp data/LM22.txt
    echo "OK: $(wc -l < data/LM22.txt) lines"
    break
  fi
done
ls -l data/LM22.txt 2>/dev/null || echo "LM22 download failed"
