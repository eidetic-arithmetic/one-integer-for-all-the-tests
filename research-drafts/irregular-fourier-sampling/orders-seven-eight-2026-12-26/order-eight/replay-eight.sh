#!/bin/sh
set -eu
src=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
run=$(mktemp -d "${TMPDIR:-/tmp}/fourier-eight.XXXXXXXX")
trap 'rm -r -- "$run"' EXIT HUP INT TERM
python3 -B "$src/eight_bounds.py"
g++ -O3 -std=c++17 -fopenmp "$src/eight-nodes.cpp" -lgmpxx -lgmp -o "$run/eight-nodes"
g++ -O3 -std=c++17 -fopenmp "$src/eight-certificate.cpp" -o "$run/eight-certificate"
cd "$run"
: "${OMP_NUM_THREADS:=2}"
export OMP_NUM_THREADS
run_queued() {
    if command -v leancap-run >/dev/null 2>&1; then
        leancap-run "$@"
    elif test -f "$src/../../../tools/lean/leancap/leancap.sh"; then
        bash "$src/../../../tools/lean/leancap/leancap.sh" --run "$@"
    else
        "$@"
    fi
}
run_queued ./eight-nodes
run_queued ./eight-certificate
