#!/bin/sh
set -eu
src=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
run=$(mktemp -d "${TMPDIR:-/tmp}/fourier-endpoints.XXXXXXXX")
trap 'rm -r -- "$run"' EXIT HUP INT TERM
run_queued() {
    if command -v leancap-run >/dev/null 2>&1; then
        leancap-run "$@"
    elif test -f "$src/../../../tools/lean/leancap/leancap.sh"; then
        bash "$src/../../../tools/lean/leancap/leancap.sh" --run "$@"
    else
        "$@"
    fi
}
: "${OMP_NUM_THREADS:=1}"
export OMP_NUM_THREADS
python3 -B "$src/endpoint_bounds.py"
g++ -O3 -std=c++17 -fopenmp "$src/endpoints.cpp" -lgmpxx -lgmp -o "$run/endpoints"
if test "$#" = 0; then
    set -- 9 10
fi
for order do
    run_queued "$run/endpoints" "$order" 0
    run_queued "$run/endpoints" "$order" 1
done
