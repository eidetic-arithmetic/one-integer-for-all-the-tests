"""Regression tests for algebraic modes, strictness, and certificate replay."""

from copy import deepcopy
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import unittest

from certificate_check import check, jointly_possible
from threshold_solver import rat, solve
from verify import T, example_polytope


def problem(matrix, threshold, vertices, visits=2):
    return {"matrix": matrix, "observation": [1] + [0] * (len(matrix) - 1),
            "threshold": threshold, "vertices": vertices, "visits": visits}


def chain_example():
    data = json.loads(Path(__file__).with_name("chain20.json").read_text())
    matrix = [[str(Fraction(x, data["common_denominator"])) for x in row]
              for row in data["matrix_numerators"]]
    return problem(matrix, data["strict_threshold"], [data["initial_distribution"]], 9)


class ThresholdTests(unittest.TestCase):
    def certified(self, data):
        result = solve(data)
        check(data, result)
        return result

    def test_paper_example(self):
        data = chain_example()
        result = self.certified(data)
        self.assertEqual(result["witness_times"], [2, 4, 7, 11, 16, 22, 29, 37, 46])
        self.assertEqual((result["last_possible"], result["maximum"]), (46, 9))
        expected = Fraction(1, 37748880 ** 2)
        for a in result["vertex_certificates"]:
            self.assertEqual(a["root_intervals"], [[str(expected), str(expected)]] * 19)
            self.assertEqual(a["tail_sign"], -1)
        data["visits"] = 10
        self.assertFalse(self.certified(data)["feasible"])

    def test_long_fraction_without_global_limit_changes(self):
        d = 10 ** 800
        data = problem([[f"1/{d}", 0], [f"{d-1}/{d}", 1]], 0, [[1, 0]])
        result = self.certified(data)
        self.assertEqual(result["maximum"], "unbounded")
        signal = result["certificate"]["layer_intervals"][0][0]
        self.assertGreater(len(signal), 4300)
        self.assertEqual(rat(signal), rat(f"1/{d}") ** 6)

    def test_zero_negative_and_periodic(self):
        base = problem([[0, 1], [1, 0]], "1/2", [[1, 0]], 900)
        pos = self.certified(base)
        self.assertEqual((pos["maximum"], pos["first"] % 2, pos["step"]),
                         ("unbounded", 0, 2))
        base["vertices"] = [[0, 1]]
        self.assertEqual(self.certified(base)["first"] % 2, 1)
        base["vertices"] = [["1/2", "1/2"]]
        self.assertIsNone(self.certified(base)["last_possible"])
        base["vertices"] = []
        self.assertEqual(self.certified(base)["maximum"], 0)
        base = problem([["1/2", "1/2"], ["1/2", "1/2"]], "1/2", [[1, 0]])
        self.assertEqual(self.certified(base)["witness_times"], [0])
        base = problem([[1]], 1, [[1]])
        self.assertFalse(self.certified(base)["feasible"])
        base["threshold"] = 2
        self.assertEqual(self.certified(base)["maximum"], 0)

    def test_irrational_with_constant_and_cancellation(self):
        data = problem([["3/4", "1/4", 0], ["1/4", "1/4", "1/2"], [0, "1/2", "1/2"]],
                       "1/3", [[1, 0, 0]])
        self.assertEqual(self.certified(data)["maximum"], "unbounded")
        data["threshold"] = "1/2"
        self.assertEqual(self.certified(data)["witness_times"], [0, 1, 2, 3])
        data["vertices"] = [["1/3", "1/3", "1/3"]]
        self.assertEqual(self.certified(data)["maximum"], 0)

    def test_mixtures_and_boundaries(self):
        overlap = example_polytope([3-4*(T-1)**2, 3-4*(T-2)**2])
        overlap["vertices"].append(overlap["vertices"][0])
        self.assertEqual(self.certified(overlap)["maximum"], 2)
        separated = example_polytope([1-(T-1)**2, 1-(T-5)**2])
        answer = self.certified(separated)
        self.assertEqual((answer["maximum"], answer["last_possible"]), (1, 5))
        self.assertFalse(answer["feasible"])
        for a, b in ((1, 1), (3, 7), (17, 2)):
            self.assertFalse(jointly_possible([(a, -b), (-a, b)], 2))
            self.assertTrue(jointly_possible([(a+1, -b), (-a, b)], 2))

    def test_small_two_state_grid(self):
        for a, b, t in product(("0", "1/3", "1"), ("0", "2/3", "1"),
                               ("0", "1/3", "1/2", "1")):
            with self.subTest(a=a, b=b, threshold=t):
                data = problem([[a, b], [str(1-Fraction(a)), str(1-Fraction(b))]],
                               t, [[0, 1], [1, 0]])
                self.certified(data)

    def test_reject_tampering(self):
        data = example_polytope([3-4*(T-1)**2, 3-4*(T-2)**2])
        answer = self.certified(data)
        for key, value in (("tail_sign", 1), ("first_tail_time", 11),
                           ("positive_prefix", [0]), ("minimal_polynomial", ["1"]),
                           ("layer_intervals", []), ("root_intervals", [])):
            with self.subTest(key=key):
                wrong = deepcopy(answer)
                self.assertNotEqual(wrong["vertex_certificates"][0][key], value)
                wrong["vertex_certificates"][0][key] = value
                with self.assertRaises(ValueError):
                    check(data, wrong)
        # A real, but suboptimal, schedule must be rejected too.
        wrong = dict(answer, witness_times=[1], witness_weights=["1", "0"],
                     maximum=1, feasible=False)
        with self.assertRaisesRegex(ValueError, "maximum cardinality"):
            check(data, wrong)
        with self.assertRaisesRegex(ValueError, "last possible"):
            check(data, dict(answer, last_possible=1))
        with self.assertRaisesRegex(ValueError, "common witness"):
            check(data, dict(answer, witness_times=[True, 2]))

    def test_domain_and_progression_checks(self):
        # Even an empty polytope cannot be certified outside the solver's domain.
        cycle = problem([[0, 0, 1], [1, 0, 0], [0, 1, 0]], 0, [])
        with self.assertRaisesRegex(ValueError, "real spectrum"):
            check(cycle, {"feasible": False, "maximum": 0, "last_possible": None})
        data = problem([[0, 1], [1, 0]], "1/2", [[1, 0]], 1)
        answer = self.certified(data)
        for key, value in (("step", 1), ("first", answer["first"] + 1), ("count", True),
                           ("witness_vertex", 1), ("last_possible", answer["first"])):
            with self.subTest(key=key), self.assertRaises(ValueError):
                check(data, dict(answer, **{key: value}))
        wrong = deepcopy(answer)
        wrong["certificate"]["root_intervals"] = [["1/2", "1"]]
        with self.assertRaisesRegex(ValueError, "Sturm root count"):
            check(data, wrong)

    def test_three_vertex_schedule_and_strict_equality(self):
        # Each of these signals can be positive on only one integer day.
        data = example_polytope([1-(T-j)**2 for j in (1, 3, 6)])
        answer = self.certified(data)
        self.assertEqual((answer["maximum"], answer["last_possible"]), (1, 6))
        # More than two candidate vertices are needed to realize all three days.
        # The first three rows of this nilpotent shift read the initial coordinates.
        shift = [[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 0], [1, 0, 0, 1]]
        verts = [[int(i == j) for j in range(4)] for i in range(3)]
        data = problem(shift, "1/4", verts, 3)
        self.assertEqual(self.certified(data)["witness_times"], [0, 1, 2])
        data["threshold"] = "1/3"
        answer = self.certified(data)
        self.assertEqual((answer["feasible"], answer["maximum"]), (False, 2))

    def test_input_errors(self):
        data = problem([[1]], 0, [[1]])
        for key, value in (("matrix", []), ("matrix", [[1, 2]]), ("matrix", [[0]]),
                           ("observation", []), ("threshold", "1/0"), ("threshold", 0.1),
                           ("vertices", [[2]]), ("vertices", "bad"), ("visits", True),
                           ("visits", 0)):
            with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                solve(dict(data, **{key: value}))
        with self.assertRaisesRegex(ValueError, "nonreal spectrum"):
            solve(problem([[0, 0, 1], [1, 0, 0], [0, 1, 0]], 0, [[1, 0, 0]]))


if __name__ == "__main__":
    unittest.main()
