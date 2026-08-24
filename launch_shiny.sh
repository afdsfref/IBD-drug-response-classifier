#!/usr/bin/env bash
cd "$(dirname "$0")/shiny_app" || exit 1
mkdir -p ../../logs
setsid nohup Rscript -e 'shiny::runApp(".", host="0.0.0.0", port=3838)' > ../../logs/shiny.log 2>&1 < /dev/null &
disown || true
sleep 3
echo "shiny launcher exited"
