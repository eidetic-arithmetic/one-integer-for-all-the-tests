import Mathlib

/-!
An exact, infinite-time consequence of an aligned difference certificate.
The roots here are real and need not be distinct or rational.
-/

namespace Thresholds.Ladder
open Finset

noncomputable section

def layer (β x : ℕ → ℝ) : ℕ → ℕ → ℝ
  | 0 => x
  | i+1 => fun t => layer β x i (t+1) - β i * layer β x i t

variable {β x : ℕ → ℝ} {e t : ℕ}

theorem aligned (positive : ∀ i < e, 0 < β i)
    (annihilated : ∀ n, layer β x e n = 0) {σ : ℝ}
    (start : ∀ i < e, 0 < σ * layer β x i t) (n : ℕ) :
    ∀ i < e, 0 < σ * layer β x i (t+n) := by
  induction n with
  | zero => exact start
  | succ n ih =>
    intro i hi
    have lower : 0 ≤ σ * layer β x (i+1) (t+n) := by
      rcases lt_or_eq_of_le (Nat.succ_le_of_lt hi) with h | h
      · exact (ih (i+1) h).le
      · change i+1 = e at h
        rw [h, annihilated, mul_zero]
    have h := mul_pos (positive i hi) (ih i hi)
    rw [layer] at lower
    rw [← Nat.add_assoc]
    linarith

theorem positive_tail (he : 0 < e) (positive : ∀ i < e, 0 < β i)
    (annihilated : ∀ n, layer β x e n = 0)
    (start : ∀ i < e, 0 < layer β x i t) (n : ℕ) : 0 < x (t+n) := by
  simpa [layer] using aligned (σ := 1) positive annihilated (by simpa using start) n 0 he

theorem negative_tail (he : 0 < e) (positive : ∀ i < e, 0 < β i)
    (annihilated : ∀ n, layer β x e n = 0)
    (start : ∀ i < e, layer β x i t < 0) (n : ℕ) : x (t+n) < 0 := by
  simpa [layer] using aligned (σ := -1) positive annihilated (by simpa using start) n 0 he

theorem zero_tail (annihilated : ∀ n, layer β x 0 n = 0) (n : ℕ) :
    x n = 0 := annihilated n

/-- The list of individually attainable times for the full vertex polytope.
A different convex combination can be used for each time in this theorem. -/
theorem possible_at {V : Type} [Fintype V] [DecidableEq V]
    (reading : V → ℕ → ℝ) (n : ℕ) :
    (∃ w : V → ℝ, (∀ i, 0 ≤ w i) ∧ (∑ i, w i) = 1 ∧
      0 < ∑ i, w i * reading i n) ↔ ∃ i, 0 < reading i n := by
  constructor
  · rintro ⟨w,hw,_,hpos⟩
    by_contra! hn
    exact hpos.not_ge (sum_nonpos fun i _ => mul_nonpos_of_nonneg_of_nonpos (hw i) (hn i))
  · rintro ⟨j,hj⟩
    refine ⟨fun i => if i = j then 1 else 0, ?_, by simp, ?_⟩
    · intro i
      by_cases h : i = j <;> simp [h]
    · simpa [ite_mul] using hj

end
end Thresholds.Ladder
