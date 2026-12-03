#!/bin/bash
# usage: chain.sh p variants_file out_file   -- sequential 18-min chunks of modq, resuming after the last DONE id
ulimit -v 2500000
p=$1; in=$2; out=$3
while true; do
  last=$(grep '^DONE' "$out" 2>/dev/null | tail -1 | awk '{print $2}')
  if [ -n "$last" ]; then awk -v L="$last" 'f{print} $1==L{f=1}' "$in" > "$out.rest"; else cp "$in" "$out.rest"; fi
  [ -s "$out.rest" ] || { echo "FINISHED $in p=$p" >> "$out"; rm -f "$out.rest"; break; }
  timeout 1080 nice -n 19 ./modq "$p" < "$out.rest" >> "$out"
done
