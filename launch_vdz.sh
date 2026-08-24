#!/usr/bin/env bash
cd "$(dirname "$0")/.." || exit 1
mkdir -p logs
setsid nohup Rscript scripts/download_vdz.R > logs/download_vdz.log 2>&1 < /dev/null &
disown || true
sleep 1
echo "vdz download launcher exited"
