#!/bin/sh
# usage: guard.sh <maxload> <logfile> <cmd...> ; waits (sleep 60) while 1-min load >= maxload, then runs cmd nice 19
MAXL=$1; LOG=$2; shift 2
while :; do
  L=$(cut -d' ' -f1 /proc/loadavg)
  if awk -v l="$L" -v m="$MAXL" 'BEGIN{exit !(l<m)}'; then break; fi
  echo "$(date -u +%H:%M:%S) load $L >= $MAXL, waiting" >> "$LOG.guard"
  sleep 60
done
echo "$(date -u +%H:%M:%S) start at load $L" >> "$LOG.guard"
ulimit -c 0; ulimit -v 8000000
exec nice -n 19 "$@" > "$LOG" 2>&1
