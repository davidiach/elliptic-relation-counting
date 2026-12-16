#!/usr/bin/env bash
# Run in a new scratch directory. The supplied checker directory must contain
# the pinned Linux x86_64 executables. No installation or root access required.
set -euo pipefail
export LC_ALL=C
here=$(cd "$(dirname "$0")" && pwd)
bin=$(realpath "${1:?pass the directory containing nanoda_bin and con-leche}")
check_hash() {
  printf '%s  %s\n' "$1" "$2" | sha256sum --check -
}
check_hash 8241c5e6baa29490aa118d382f97961b208ae730fdb96545c2abed74c9ece5a8 "$bin/nanoda_bin"
check_hash a6380d68b4fb364189821dd4692569c11536de0a1e3aaefea06028c0d67bb193 "$bin/con-leche"
mkdir artifacts logs
tag=ec-dlog-lean-v1
base=https://github.com/kzoacn/math
git clone -q --depth 1 --branch "$tag" "$base.git" source
test "$(git -C source rev-parse HEAD)" = da1a0f64cfafdffb6dc58934c458d2684a0ea0b2
C=source/lean/ec-dlog-lean/checks
for a in source proof; do
  curl -fsSL --retry 2 "$base/releases/download/$tag/ec-dlog-lean-$a.zip" -o "$a.zip"
done
check_hash 37213e501ae6136bf46f6b45fd1b6e15b1fe8b55b1f57a36755b0b269a3b357f proof.zip
python3 -BS "$here/audit_release.py" source source.zip | tee logs/release_check.txt
unzip -q proof.zip
(cd proof && sha256sum -c "../$C/logs/archives.sha256")
for s in solve statement; do
  zstd -qd "proof/$s.ndjson.zst" -o "artifacts/$s.ndjson"
done
sha256sum -c "$C/logs/linked-exports.sha256"
check_hash 7a3d98ef50a03d6e711a17ff20e8d8bdbc3889ad3ae66ac7c9651eab08d55de9 "$C/inspect_export.py"
check_hash 81525158fcf2d2a4746117edd05c332669d4fb05fca3b3e17e1a0b946a887894 "$C/nanoda-linked.json"
python3 -BS "$C/inspect_export.py" artifacts/{statement,solve}.ndjson --linked | tee logs/inspect.txt
python3 -BS "$here/audit_semantics.py" artifacts | tee logs/semantics.txt
ulimit -s 131072
RAYON_NUM_THREADS=3 "$bin/nanoda_bin" "$C/nanoda-linked.json" 2>&1 | tee logs/nanoda.txt
grep -Fxq 'Checked 81097 declarations with no errors' logs/nanoda.txt
"$bin/con-leche" --verified --jobs=5 --progress=5000 artifacts/solve.ndjson 2>&1 | tee logs/con-leche.txt
grep -Fq 'accepted 78383 declarations (--verified)' logs/con-leche.txt
echo 'Both external kernels accepted the pinned linked export.'
