#!/bin/bash
# Log free memory, disk, and RSS of python processes every 60 s.  Usage: monitor.sh LOGFILE
while true; do
  echo "$(date +%H:%M:%S) mem_avail_MB=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo) disk_free_GB=$(df -BG --output=avail / | tail -1 | tr -d ' G') py=[$(ps -C python3 -o pid=,rss=,etimes= --no-headers | awk '{printf "%s:%dMB:%ds ",$1,$2/1024,$3}')]" >> "$1"
  sleep 60
done
