#!/bin/sh
# ASan acceptance: build the dedicated sanitizer tree, run every CTest suite
# (including the mobile moving-position and legacy SURVEY 1 paths under
# AddressSanitizer), then run the full mobile end-to-end chain with the ASan
# binary.  Usage: tools/accept-asan.sh [build-dir]
set -eu
root=$(CDPATH='' cd "$(dirname "$0")/.." && pwd)
build="${1:-$root/build-asan}"
cmake -S "$root" -B "$build" -DCMAKE_BUILD_TYPE=Debug -DTHERMAL_ASAN=ON
cmake --build "$build" --parallel 4
ctest --test-dir "$build" --output-on-failure
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
sh "$root/tools/mobile_flow.sh" "$build/thermal-handoff" "$root" "$work/mobile"
echo "ASan acceptance passed"
