#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
mkdir -p .build

python3 -B verify.py
python3 -B check_compiler.py
python3 -B -m unittest -v test_thresholds
python3 -B threshold_solver.py < polytope-example.json > .build/solution.json
python3 -B certificate_check.py polytope-example.json .build/solution.json
latexmk -pdf -halt-on-error -interaction=nonstopmode -outdir=.build paper.tex
cd Lean
lake build
lake env lean Audit.lean > ../.build/axioms.tmp
diff -u AXIOM-AUDIT.txt ../.build/axioms.tmp
mv ../.build/axioms.tmp ../.build/axioms.txt
# Load one module at a time to keep the replay's memory use bounded.
for module in Thresholds.VisitWindows Thresholds.Markov20 Thresholds.SampleClock Thresholds.Convex Thresholds.Dynamics Thresholds.Concrete Thresholds.Ladder Thresholds.Body Thresholds.Reduction Thresholds.Inverse Thresholds.Labels Thresholds.Symmetric Thresholds.Observation Thresholds.Algebraic Thresholds.Hyperplane; do
  lake env leanchecker -v "$module"
done
cp ../.build/axioms.txt ../.build/.verified.tmp
mv ../.build/.verified.tmp ../.build/.verified
printf "%s\n" "Checks passed."
