import Std

namespace Thresholds.SampleClock

/-- The entry of 20 E N D, where N differentiates degree-18 polynomials. -/
def drift (i j : Nat) : Int :=
  if i < 18 then (if j == i+1 then 19 else -1) * ((i : Int)+1)
  else if i == 18 then 0
  else if j < 19 then 171-20*(j : Int) else 171

def indices := List.range 20

theorem zero_sums :
    (indices.all fun i => (indices.map (drift i)).sum == 0) = true ∧
    (indices.all fun j => (indices.map (fun i => drift i j)).sum == 0) = true := by
  decide +kernel

theorem exact_off_diagonal_floor :
    (indices.all fun i => indices.all fun j => i == j || drift i j ≥ -189) = true ∧
    drift 19 18 = -189 := by
  decide +kernel

/-- Off-diagonal entries of 20 times the rational generator at rate 200. -/
theorem rational_generator_floor :
    (indices.all fun i => indices.all fun j => i == j || 200 + drift i j ≥ 11) = true ∧
    200 + drift 19 18 = 11 := by
  decide +kernel

end Thresholds.SampleClock
