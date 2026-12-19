"""Parse both convex-source outputs and check a witness and a rejected window with Z3."""
import ctypes
import ctypes.util
import json
from pathlib import Path

from convex_source import compile_source


def evaluate(script):
    lib = ctypes.CDLL(ctypes.util.find_library("z3") or "libz3.so.4")
    ptr = ctypes.c_void_p
    for name, args, result in [
        ("Z3_mk_config", [], ptr), ("Z3_mk_context", [ptr], ptr),
        ("Z3_del_config", [ptr], None), ("Z3_del_context", [ptr], None),
        ("Z3_eval_smtlib2_string", [ptr,ctypes.c_char_p], ctypes.c_char_p)
    ]:
        fn = getattr(lib,name)
        fn.argtypes, fn.restype = args,result
    config = lib.Z3_mk_config()
    context = lib.Z3_mk_context(config)
    lib.Z3_del_config(config)
    try:
        return lib.Z3_eval_smtlib2_string(context,script.encode()).decode().strip()
    finally:
        lib.Z3_del_context(context)


def refute(program, checks):
    """Each listed counterexample must be unsatisfiable. Reject unknown."""
    commands = [f"(push) (assert {p}) (check-sat) (pop)" for p in checks]
    result = evaluate("(set-option :timeout 10000)\n" + program + "\n".join(commands))
    if result.splitlines() != ["unsat"] * len(checks):
        raise AssertionError(f"Unexpected answers for {checks}: {result}")
    return len(checks)


def run():
    data = json.loads(Path(__file__).with_name("convex-example.json").read_text())
    A = 4 * 1024**4
    count = 0
    for sup in (False, True):
        for closed in (False, True):
            checks = [
                f"(not (admissible 7 14 (/ 1 1024) {A}))",
                f"(admissible 7 15 (/ 1 1024) {A})",
                f"(admissible 7 14 (/ 1 1024) {3 * 1024**4})",  # strict amplitude
                f"(not (= (window 7 7 14 {A}) 1))",
                f"(>= (window 8 7 14 {A}) (- 2))",
                "(allowed 1 0 0 0 0 1)",  # sum != 1
                "(allowed 1 0 0 0 0 0)",  # simplex boundary
                # All entries positive and sum one, but far outside the coefficient ball.
                "(allowed (/ 1 2) (/ 1 10) (/ 1 10) (/ 1 10) (/ 1 10) (/ 1 10))",
                "(allowed (- 1) 2 0 0 0 0)",
            ]
            if not closed:
                # At the radius 1/60 itself, an open source rejects the point.
                checks.append("(allowed (/ 11 60) (/ 1 6) (/ 1 6) (/ 1 6) (/ 1 6) (/ 3 20))")
            count += refute(compile_source(data, closed, sup), checks)
            nine = {"variables": 9, "terms": [[1, [1] * 9]]}
            count += refute(compile_source(nine, closed, sup),
                            ["(not (= (inputF 1 2 3 4 5 6 7 8 9) 362880))"])
    for terms, at_three in [([], "0"), ([[-7, [0]]], "(- 7)"),
                            ([[2, [5]], [-1, [5]], [-3, [0]]], "240")]:
        program = compile_source({"variables": 1, "terms": terms})
        count += refute(program, [f"(not (= (inputF 3) {at_three}))"])
    for bad in [None, {}, {"variables": True, "terms": []}, {"variables": 0, "terms": []},
                *[{"variables": 1, "terms": [term]} for term in
                  [None, [2], [1, None], [0, [0, 0]], [1, [-1]], [1, [True]], [1.0, [2]]]]]:
        try:
            compile_source(bad)
        except ValueError:
            continue
        raise AssertionError(f"Accepted malformed polynomial {bad}")
    print(f"Passed {count} exact SMT checks for open and compact sources and both coefficient norms.")


if __name__ == "__main__":
    run()
