import Thresholds.Dynamics
import Thresholds.Markov20

/-!
Lift the integer entries to a real matrix. Pascal's recurrence on the
column differences is checked on the finite table, then used symbolically
to identify the translation matrix. No approximation of the powers is used.
-/

namespace Thresholds.Concrete
open Matrix Finset Thresholds.Dynamics Markov20

private def gap (i j : ℕ) : ℤ := entry i j - entry i 19

section
set_option maxRecDepth 100000
set_option maxHeartbeats 5000000

private theorem sums :
    ∀ i : Fin 20, ((List.range 20).map (entry i.val)).sum = 754977600 := by
  decide +kernel

private theorem pascal :
    (∀ j : Fin 19, gap 0 j.val = 20) ∧
    (∀ i : Fin 18, gap (i.val+1) 0 = 0) ∧
    (∀ i j : Fin 18, gap (i.val+1) (j.val+1) = gap i.val j.val + gap (i.val+1) j.val) ∧
    (∀ j : Fin 19, gap 19 j.val = -20 * 2^j.val) := by
  decide +kernel

end

theorem column_identity (i j : ℕ) (hi : i < 19) (hj : j < 19) :
    entry i j - entry i 19 = 20 * (j.choose i : ℤ) := by
  change gap i j = _
  induction j generalizing i with
  | zero =>
    cases i with
    | zero => simpa using pascal.1 0
    | succ i =>
      rw [pascal.2.1 ⟨i,by omega⟩, Nat.choose_eq_zero_of_lt (by omega)]
      simp
  | succ j ih =>
    cases i with
    | zero =>
      rw [pascal.1 ⟨j+1,hj⟩, Nat.choose_zero_right]
      simp
    | succ i =>
      rw [pascal.2.2.1 ⟨i,by omega⟩ ⟨j,by omega⟩, Nat.choose_succ_succ,
          ih _ (by omega) (by omega), ih _ (by omega) (by omega), Nat.cast_add, mul_add]

noncomputable section

def P : Matrix (Fin 20) (Fin 20) ℝ :=
  fun i j => (entry i.val j.val : ℝ) / 754977600

def uniform : Fin 20 → ℝ := fun _ => 1/20

def embedding : Matrix (Fin 20) (Fin 19) ℝ := fun i j =>
  (if i = j.castSucc then 1 else 0) - (if i = Fin.last 19 then 1 else 0)

theorem row_sum (i : Fin 20) : ∑ j, P i j = 1 := by
  have hs : ∑ j : Fin 20, entry i.val j.val = 754977600 := by
    rw [Fin.sum_univ_eq_sum_range (entry i.val), ← List.toFinset_range,
        List.sum_toFinset _ List.nodup_range, sums]
  have hc : ∑ j : Fin 20, (entry i.val j.val:ℝ) = 754977600 := by exact_mod_cast hs
  unfold P
  rw [← sum_div, hc]
  norm_num

theorem stationary : P *ᵥ uniform = uniform := by
  ext i
  simp only [mulVec, dotProduct, uniform, ← sum_mul, row_sum, one_mul]

theorem first (v : Coeff 18) : (embedding *ᵥ v) 0 = v 0 := by
  have he (i : Fin 19) : (0:Fin 20) = i.castSucc ↔ i = 0 := by
    change (0:Fin 19).castSucc = i.castSucc ↔ i = 0
    rw [(Fin.castSucc_injective 19).eq_iff, eq_comm]
  simp [mulVec, dotProduct, embedding, he, ite_mul]

theorem embedding_diff (i : Fin 20) (j : Fin 19) :
    (P * embedding) i j = P i j.castSucc - P i (Fin.last 19) := by
  simp [Matrix.mul_apply, embedding, mul_sub, sum_sub_distrib, mul_ite]

theorem embedding_row (i j : Fin 19) :
    (embedding * Dynamics.translate 18) i.castSucc j = Dynamics.translate 18 i j := by
  simp only [Matrix.mul_apply, embedding, Fin.castSucc_ne_last, ite_false, sub_zero]
  simp [ite_mul]

theorem embedding_last (j : Fin 19) :
    (embedding * Dynamics.translate 18) (Fin.last 19) j = -2^j.val := by
  have hs := translate_column 1 j
  simp only [one_pow, one_mul, one_add_one_eq_two] at hs
  have hl (i : Fin 19) : Fin.last 19 ≠ i.castSucc := (Fin.castSucc_ne_last i).symm
  simp only [Matrix.mul_apply, embedding, hl, ite_false]
  simp [hs, sum_neg_distrib]

theorem intertwines :
    P * embedding = (1/37748880:ℝ) • (embedding * Dynamics.translate 18) := by
  ext i j
  rw [embedding_diff, Matrix.smul_apply, smul_eq_mul]
  induction i using Fin.lastCases with
  | last =>
    rw [embedding_last]
    have H : (entry 19 j.val:ℝ) - entry 19 19 = -20 * 2^j.val := by
      exact_mod_cast pascal.2.2.2 j
    unfold P
    rw [← sub_div, Fin.val_castSucc, Fin.val_last, H]
    ring
  | cast i =>
    rw [embedding_row]
    have H : (entry i.val j.val:ℝ) - entry i.val 19 = 20 * (j.val.choose i.val:ℝ) := by
      exact_mod_cast column_identity _ _ i.isLt j.isLt
    unfold P Dynamics.translate
    rw [← sub_div, Fin.val_castSucc, Fin.val_castSucc, Fin.val_last, H]
    ring

theorem exact_readout (c : Coeff 18) (n : ℕ) :
    (P^n *ᵥ (uniform + embedding *ᵥ c)) 0 - 1/20 =
      (1/37748880:ℝ)^n * value c n :=
  readout 0 stationary intertwines first c n

theorem threshold_iff (c : Coeff 18) (n : ℕ) :
    1/20 < (P^n *ᵥ (uniform + embedding *ᵥ c)) 0 ↔ 0 < value c n :=
  above_iff 0 stationary intertwines first (by norm_num) c n

end
end Thresholds.Concrete
