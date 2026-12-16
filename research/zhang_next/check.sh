#!/usr/bin/env bash
# Run these checks from a fresh checkout after preparing ../zhang_rates.
set -euo pipefail
cd "$(dirname "$0")"
here=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for test in bins endpoint joint slope tail trade; do
  python3 -B "check_$test.py" > "$tmp/$test.txt"
  diff -u "evidence/$test.txt" "$tmp/$test.txt"
  echo "PASS $test"
done
check_proof() {
  local name=$1
  local transcript=$2
  if [[ ${CHECK_DIRECT_LEAN:-0} == 1 ]]; then
    lean -DwarningAsError=true "$name.lean" > "$tmp/$transcript.txt" || { cat "$tmp/$transcript.txt"; return 1; }
  else
    (cd ../zhang_rates && lake env lean -DwarningAsError=true "$here/$name.lean") > "$tmp/$transcript.txt" || { cat "$tmp/$transcript.txt"; return 1; }
  fi
  diff -u "evidence/$transcript.txt" "$tmp/$transcript.txt"
  echo "PASS $name.lean"
}
check_proof JointClock lean-joint
check_proof SharpTrade lean-trade
check_proof Endpoint lean-endpoint
check_proof Slope lean-slope
check_proof Tail lean-tail
