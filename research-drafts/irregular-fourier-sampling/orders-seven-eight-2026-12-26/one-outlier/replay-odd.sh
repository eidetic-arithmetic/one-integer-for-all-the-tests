#!/bin/sh
set -eu
src=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
run=$(mktemp -d "${TMPDIR:-/tmp}/fourier-odd.XXXXXXXX")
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
python3 -B "$src/odd_bounds.py"
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all "$src/odd.cpp" -o "$run/odd"
run_queued "$run/odd"
run_queued python3 -B "$src/odd_scalar.py"
run_queued python3 -B "$src/odd_kernel.py"
