#!/usr/bin/env bash
cd "$(dirname "$0")/.." || exit 1
mkdir -p logs
setsid nohup Rscript scripts/download_run_cmap.R > logs/cmap_run.log 2>&1 < /dev/null &
disown || true
echo "cmap run launched"
