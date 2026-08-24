#!/usr/bin/env bash
## 只负责启动下载任务并立即返回（避免 SSH 会话挂住）
cd "$(dirname "$0")/.." || exit 1
mkdir -p logs
setsid nohup Rscript scripts/download_geo_data.R > logs/download.log 2>&1 < /dev/null &
disown || true
sleep 2
echo "download launcher exited; processes:"
pgrep -af "R --no-echo" | head -5 || true
