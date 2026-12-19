import Mathlib

/-!
Translation in the monomial basis, iteration of an intertwining identity,
and the strict marginal test for every starting coefficient vector.
-/

namespace Thresholds.Dynamics
open Finset Matrix

noncomputable section
variable {k s : ℕ}

abbrev Coeff (k : ℕ) := Fin (k+1) → ℝ

def translate (k : ℕ) : Matrix (Fin (k+1)) (Fin (k+1)) ℝ :=
  fun i j => j.val.choose i.val

def value (c : Coeff k) (t : ℝ) := ∑ i, t^i.val * c i

theorem translate_column (x : ℝ) (j : Fin (k+1)) :
    ∑ i, x^i.val * translate k i j = (x+1)^j.val := by
  rw [add_pow]
  simp only [one_pow, mul_one]
  unfold translate
  rw [Fin.sum_univ_eq_sum_range (fun i => x^i * (j.val.choose i:ℝ)) (k+1)]
  symm
  apply sum_subset (range_subset_range.mpr j.isLt)
  intro i _ hi
  rw [mem_range] at hi
  rw [Nat.choose_eq_zero_of_lt (by omega), Nat.cast_zero, mul_zero]

theorem value_translate (c : Coeff k) (x : ℝ) :
    value (translate k *ᵥ c) x = value c (x+1) := by
  simp only [value, mulVec, dotProduct, mul_sum, ← mul_assoc]
  rw [sum_comm]
  simp only [← sum_mul, translate_column]

theorem value_iterate (c : Coeff k) (x : ℝ) (n : ℕ) :
    value ((translate k)^n *ᵥ c) x = value c (x+n) := by
  induction n generalizing x with
  | zero => simp
  | succ n ih =>
    rw [pow_succ', ← mulVec_mulVec, value_translate, ih, Nat.cast_succ]
    congr 1
    ring

theorem value_zero (c : Coeff k) : value c 0 = c 0 := by
  unfold value
  rw [sum_eq_single 0]
  · simp
  · intro j _ hj
    rw [zero_pow (mt Fin.val_eq_zero_iff.mp hj), zero_mul]
  · simp

theorem first_coefficient (c : Coeff k) (n : ℕ) :
    ((translate k)^n *ᵥ c) 0 = value c n := by
  rw [← value_zero ((translate k)^n *ᵥ c), value_iterate, zero_add]

variable {M : Matrix (Fin s) (Fin s) ℝ} {π : Fin s → ℝ}
    {E : Matrix (Fin s) (Fin (k+1)) ℝ} {ρ : ℝ}

theorem dynamics (stationary : M *ᵥ π = π)
    (step : M * E = ρ • (E * translate k)) (c : Coeff k) (n : ℕ) :
    M^n *ᵥ (π + E *ᵥ c) = π + ρ^n • (E *ᵥ ((translate k)^n *ᵥ c)) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ' M, ← mulVec_mulVec, ih, mulVec_add, stationary, mulVec_smul,
        mulVec_mulVec, step, smul_mulVec, smul_smul, pow_succ ρ, pow_succ' (translate k),
        ← mulVec_mulVec, ← mulVec_mulVec]

theorem readout (a : Fin s) (stationary : M *ᵥ π = π)
    (step : M * E = ρ • (E * translate k)) (first : ∀ v, (E *ᵥ v) a = v 0)
    (c : Coeff k) (n : ℕ) :
    (M^n *ᵥ (π + E *ᵥ c)) a - π a = ρ^n * value c n := by
  rw [dynamics stationary step, Pi.add_apply, Pi.smul_apply, smul_eq_mul, first,
    first_coefficient, add_sub_cancel_left]

theorem above_iff (a : Fin s) (stationary : M *ᵥ π = π)
    (step : M * E = ρ • (E * translate k)) (first : ∀ v, (E *ᵥ v) a = v 0)
    (hρ : 0 < ρ) (c : Coeff k) (n : ℕ) :
    π a < (M^n *ᵥ (π + E *ᵥ c)) a ↔ 0 < value c n := by
  rw [← sub_pos, readout a stationary step first, mul_pos_iff_of_pos_left (pow_pos hρ n)]

end
end Thresholds.Dynamics
