#!/usr/bin/env bash
set -u

## IBD 云任务看门狗：监控后台任务完成状态
## 用法: bash watchdog.sh                # 等全部跑完
##       bash watchdog.sh --once         # 只打一次状态

cd "$(dirname "$0")" || exit 1

is_done() {
  local tag="$1"
  grep -q "$tag" logs/*.log 2>/dev/null && return 0 || return 1
}

print_status() {
  echo "===== $(date '+%F %T') ====="
  echo "[进程]"
  pgrep -af "Rscript" | grep -v grep || echo "  无 Rscript 在跑"
  echo "[日志大小]"
  ls -l logs/ 2>/dev/null || echo "  无日志目录"
  echo "[结果]"
  ls -lh results/ 2>/dev/null | head -20 || echo "  results 为空"
  echo "[检查点]"
  is_done "ALL DONE|全部下载完成" && echo "  任务全部完成" || echo "  任务进行中"
}

if [ "${1:-}" = "--once" ]; then
  print_status
  exit 0
fi

## 循环等待，直到没有 Rscript 进程且日志有完成标记
while pgrep -x Rscript >/dev/null 2>&1; do
  print_status
  sleep 300
done
print_status
echo "WATCHDOG EXIT: no running Rscript processes."
