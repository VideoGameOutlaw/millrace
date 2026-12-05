#!/bin/sh
# Compares the JavaScript port with the C++ solver.
#   sh scripts/parity.sh                 use the committed reference states
#   sh scripts/parity.sh path/millrace   regenerate the states with that binary
#   sh scripts/parity.sh path/millrace --check    also require that binary to
#                                        reproduce the committed states exactly
#   sh scripts/parity.sh path/millrace --update   rewrite the references
set -eu
root=$(cd "$(dirname "$0")/.." && pwd)
if [ "$#" -eq 0 ]; then
  exec node "$root/web/test/parity.mjs"
fi
bin=$1
mode=${2:-}
ref="$root/web/test/reference"
if [ "$mode" = "--update" ]; then
  out=$ref
else
  out=$(mktemp -d)
  trap 'rm -rf "$out"' EXIT
fi
for m in pic flip apic; do
  "$bin" --scene parity --nx 40 --method "$m" --seed 1 --frames 160 --fixed-dt 0.004 \
    --state "$out/parity-$m.txt" 2>/dev/null
done
"$bin" --scene dam --nx 48 --method flip --seed 1 --frames 40 --frame-dt 0.01 \
  --state "$out/dam-flip-cfl.txt" 2>/dev/null
if [ "$mode" = "--check" ]; then
  for f in parity-pic parity-flip parity-apic dam-flip-cfl; do
    cmp "$out/$f.txt" "$ref/$f.txt"
    echo "ok   $f.txt is identical to the committed state"
  done
  exit 0
fi
node "$root/web/test/parity.mjs" "$out"
