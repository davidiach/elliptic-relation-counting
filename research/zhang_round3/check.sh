#!/usr/bin/env bash
# Run the local reductions and compare with the committed transcripts.
set -euo pipefail
cd "$(dirname "$0")"
here=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
unset PYTHONOPTIMIZE
check_python() {
  local name=$1 script=$2
  python3 -B "$script" > "$tmp/$name.txt"
  diff -u "evidence/$name.txt" "$tmp/$name.txt"
  echo "PASS $script"
}
for test in fractional spread saddle clustered direct_carry; do
  check_python "$test" "check_$test.py"
done
check_python reserve test_small_characteristic_reserve.py
check_lean_source() {
  local name=$1 log=lean-$2
  if [[ ${CHECK_DIRECT_LEAN:-0} == 1 ]]; then
    lean -DwarningAsError=true "$name.lean" > "$tmp/$log.txt" || { cat "$tmp/$log.txt"; return 1; }
  else
    (cd ../zhang_rates && lake env lean -DwarningAsError=true "$here/$name.lean") > "$tmp/$log.txt" || { cat "$tmp/$log.txt"; return 1; }
  fi
  diff -u "evidence/$log.txt" "$tmp/$log.txt"
  echo "PASS $name.lean"
}
check_lean_source PairDigits pair
check_lean_source Slice slice
check_lean_source Spread spread
check_lean_source DirectCarry carry
