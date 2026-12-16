#!/usr/bin/env bash
# Execute the finite tests and check the local Lean lemmas against their recorded outputs.
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for test in branch carry concentration streaming windows; do
  python3 -B "check_$test.py" > "$tmp/$test.txt"
  diff -u "evidence/$test.txt" "$tmp/$test.txt"
  echo "PASS $test"
done
check_lean_file() {
  local name=$1
  local transcript=$2
  if [[ ${CHECK_DIRECT_LEAN:-0} == 1 ]]; then
    lean -DwarningAsError=true "$name.lean" > "$tmp/$transcript.txt" || { cat "$tmp/$transcript.txt"; return 1; }
  else
    lake env lean -DwarningAsError=true "$name.lean" > "$tmp/$transcript.txt" || { cat "$tmp/$transcript.txt"; return 1; }
  fi
  diff -u "evidence/$transcript.txt" "$tmp/$transcript.txt"
  echo "PASS $name.lean"
}
check_lean_file Branch lean
check_lean_file Exceptional exceptional
check_lean_file Recovery recovery
check_lean_file Window window-lean
