#!/usr/bin/env bash
cd "$(dirname "$0")/.." || exit 1
mkdir -p logs
setsid nohup Rscript scripts/scrna_seurat_v3.R > logs/scrna_seurat.log 2>&1 < /dev/null &
disown || true
echo "scrna seurat launched"
