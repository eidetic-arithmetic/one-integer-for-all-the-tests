#!/bin/sh
set -eu
src=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
run=$(mktemp -d "${TMPDIR:-/tmp}/fourier-seven.XXXXXXXX")
trap 'rm -r -- "$run"' EXIT HUP INT TERM
python3 -B "$src/seven_bounds.py"
g++ -O3 -std=c++17 -fopenmp "$src/seven.cpp" -lgmpxx -lgmp -o "$run/seven"
cd "$run"
: "${OMP_NUM_THREADS:=2}"
export OMP_NUM_THREADS
if command -v leancap-run >/dev/null 2>&1; then
    leancap-run ./seven "$@"
elif test -f "$src/../../tools/lean/leancap/leancap.sh"; then
    bash "$src/../../tools/lean/leancap/leancap.sh" --run ./seven "$@"
else
    ./seven "$@"
fi
