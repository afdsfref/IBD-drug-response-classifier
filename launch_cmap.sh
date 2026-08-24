#!/usr/bin/env bash
cd "$(dirname "$0")/.." || exit 1
mkdir -p logs
setsid nohup Rscript scripts/install_cmap.R > logs/cmap_install.log 2>&1 < /dev/null &
disown || true
echo "cmap install launched"
