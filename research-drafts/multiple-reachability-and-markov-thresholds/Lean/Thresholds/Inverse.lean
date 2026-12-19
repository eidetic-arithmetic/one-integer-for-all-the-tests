import Thresholds.Body

/-!
Realize a prescribed monic product by a fixed quadratic readout of a
translation orbit in one fewer coefficient. The order of the roots is
irrelevant. All statements here allow arbitrary degree at least two.
-/

namespace Thresholds.Inverse

open Matrix Finset Polynomial Thresholds.Dynamics Body

noncomputable section
variable {k : ℕ}

def rootsPoly (z : Fin (k+2) → ℝ) : Polynomial ℝ := ∏ i, (X - C (z i))

def center (z : Fin (k+2) → ℝ) : ℝ := (∑ i, z i) / ((k:ℝ) + 2)

theorem sum_center (z : Fin (k+2) → ℝ) : ∑ i, z i = ((k:ℝ)+2) * center z := by
  unfold center
  field_simp

theorem roots_degree (z : Fin (k+2) → ℝ) : (rootsPoly z).natDegree = k+2 := by
  unfold rootsPoly
  rw [natDegree_prod _ _ (fun i _ => X_sub_C_ne_zero _)]
  simp

theorem roots_eval (z : Fin (k+2) → ℝ) (t : ℝ) :
    (rootsPoly z).eval t = ∏ i, (t-z i) := by
  simp [rootsPoly, eval_prod]

theorem roots_top (z : Fin (k+2) → ℝ) : (rootsPoly z).coeff (k+2) = 1 := by
  have hm : (rootsPoly z).Monic := monic_prod_X_sub_C z univ
  rw [← roots_degree z, hm.coeff_natDegree]

theorem roots_next (z : Fin (k+2) → ℝ) :
    (rootsPoly z).coeff (k+1) = -((k:ℝ)+2) * center z := by
  have h := prod_X_sub_C_coeff_card_pred univ z (by simp)
  rw [card_univ, Fintype.card_fin, show k+2-1 = k+1 by omega, sum_center] at h
  rw [neg_mul]
  exact h

theorem quotient (z : Fin (k+2) → ℝ) :
    ∃ R : Polynomial ℝ,
      R * (X - C (center z)) = rootsPoly z - C ((rootsPoly z).eval (center z)) ∧
      R.natDegree = k+1 ∧ R.coeff (k+1) = 1 ∧ R.coeff k = -((k:ℝ)+1)*center z := by
  have hd : X - C (center z) ∣ rootsPoly z - C ((rootsPoly z).eval (center z)) :=
    dvd_iff_isRoot.mpr (by simp [IsRoot])
  obtain ⟨R,he⟩ := hd
  rw [mul_comm] at he
  have deg := congrArg natDegree he
  rw [natDegree_sub_C, roots_degree] at deg
  have hr : R ≠ 0 := by
    intro h
    simp [h] at deg
  rw [natDegree_mul hr (X_sub_C_ne_zero _),natDegree_X_sub_C] at deg
  have hdeg : R.natDegree = k+1 := by omega
  have top := congrArg (fun p : Polynomial ℝ => p.coeff (k+2)) he
  have aux : R.coeff (k+2) = 0 := coeff_eq_zero_of_natDegree_lt (by omega)
  change (_ - _ : Polynomial ℝ).coeff (k+2) = _ at top
  simp only [coeff_sub, roots_top, coeff_C, Nat.succ_ne_zero, ite_false,
    sub_zero, coeff_mul_X_sub_C, aux, zero_mul] at top
  refine ⟨R,he.symm,hdeg,top.symm,?_⟩
  have h := congrArg (fun p : Polynomial ℝ => p.coeff (k+1)) he
  simp only [coeff_sub, roots_next, coeff_C, Nat.succ_ne_zero, ite_false, sub_zero,
    coeff_mul_X_sub_C, top.symm, one_mul] at h
  linarith

def lead (c : Coeff (k+1)) := c (Fin.last (k+1))

def second (c : Coeff (k+1)) := c (Fin.last k).castSucc

def linear (c : Coeff (k+1)) (t : ℝ) := lead c * t + second c / ((k:ℝ)+1)

def hits (c : Coeff (k+1)) := c 0 * (second c / ((k:ℝ)+1)) = 1

theorem realize_scaled (z : Fin (k+2) → ℝ) (a : ℝ) :
    ∃ c : Coeff (k+1), lead c = a ∧ second c = -((k:ℝ)+1)*a*center z ∧
      ∀ t : ℝ, value c t * linear c t =
        a^2 * ((∏ i, (t-z i)) - (rootsPoly z).eval (center z)) := by
  obtain ⟨R,hR,hd,ht,hb⟩ := quotient z
  let c := a • vector (k+1) R
  have hlead : lead c = a := by simp [lead,c,vector,ht]
  have hsecond : second c = -((k:ℝ)+1)*a*center z := by
    simp only [second,c,vector,Pi.smul_apply,smul_eq_mul,Fin.val_castSucc,Fin.val_last,hb]
    ring
  refine ⟨c,hlead,hsecond,fun t => ?_⟩
  have hl : linear c t = a * (t-center z) := by
    rw [linear,hlead,hsecond]
    field_simp
    ring
  have heval := congrArg (eval t) hR
  simp only [eval_mul, eval_sub, eval_C, eval_X, roots_eval] at heval
  rw [hl, value_smul, vector_eval hd.le, roots_eval, ← heval]
  ring

theorem realize_quadric (z : Fin (k+2) → ℝ) (hs : (rootsPoly z).eval (center z) < 0) :
    ∃ c : Coeff (k+1), 0 < lead c ∧
      ∀ t : ℝ, value c t * linear c t - 1 = (lead c)^2 * ∏ i, (t-z i) := by
  let a := (Real.sqrt (-(rootsPoly z).eval (center z)))⁻¹
  have hp : 0 < a := inv_pos.mpr (Real.sqrt_pos_of_pos (neg_pos.mpr hs))
  have ha : a^2 * (rootsPoly z).eval (center z) = -1 := by
    unfold a
    rw [inv_pow, Real.sq_sqrt (by linarith),inv_neg,neg_mul,inv_mul_cancel₀ hs.ne]
  obtain ⟨c,hc,_,he⟩ := realize_scaled z a
  refine ⟨c,hc.symm ▸ hp,fun t => ?_⟩
  rw [he,hc,mul_sub,ha]
  ring

def state (c : Coeff (k+1)) (n : ℕ) := (Dynamics.translate (k+1))^n *ᵥ c

theorem shift_lead (c : Coeff (k+1)) :
    lead (Dynamics.translate (k+1) *ᵥ c) = lead c := by
  unfold lead mulVec dotProduct
  rw [Fin.sum_univ_castSucc]
  have hz (i : Fin (k+1)) : i.val.choose (k+1) = 0 := Nat.choose_eq_zero_of_lt i.isLt
  simp [Dynamics.translate,hz]

theorem shift_second (c : Coeff (k+1)) :
    second (Dynamics.translate (k+1) *ᵥ c) = second c + ((k:ℝ)+1) * lead c := by
  unfold second lead mulVec dotProduct
  rw [Fin.sum_univ_castSucc, Fin.sum_univ_castSucc]
  have hz (i : Fin k) : i.val.choose k = 0 := Nat.choose_eq_zero_of_lt i.isLt
  simp [Dynamics.translate,hz,Nat.choose_succ_self_right]

theorem state_coeff (c : Coeff (k+1)) (n : ℕ) :
    lead (state c n) = lead c ∧
    second (state c n) = second c + n * ((k:ℝ)+1) * lead c := by
  induction n with
  | zero => simp [state]
  | succ n ih =>
    have he : state c (n+1) = Dynamics.translate (k+1) *ᵥ state c n := by
      rw [state, pow_succ', ← mulVec_mulVec]
      rfl
    rw [he,shift_lead,shift_second,ih.1,ih.2,Nat.cast_succ]
    exact ⟨rfl, by ring⟩

theorem distinct_states {c : Coeff (k+1)} (ha : lead c ≠ 0) :
    Function.Injective (state c) := by
  intro m n he
  have h := congrArg second he
  rw [(state_coeff c m).2, (state_coeff c n).2] at h
  have hmn := mul_right_cancel₀ (by positivity : (k:ℝ)+1 ≠ 0)
    (mul_right_cancel₀ ha (add_left_cancel h))
  exact_mod_cast hmn

theorem test (c : Coeff (k+1)) (n : ℕ) :
    hits (state c n) ↔ value c n * linear c n = 1 := by
  have first : state c n 0 = value c n := first_coefficient c n
  have hl : second (state c n) / ((k:ℝ)+1) = linear c n := by
    rw [(state_coeff c n).2,linear]
    field_simp
    ring
  rw [hits,first,hl]

theorem prescribed_times (z : Fin (k+2) → ℝ) (hs : (rootsPoly z).eval (center z) < 0) :
    ∃ c : Coeff (k+1), 0 < lead c ∧ Function.Injective (state c) ∧
      ∀ n : ℕ, hits (state c n) ↔ ∃ i, (n:ℝ) = z i := by
  obtain ⟨c,hc,he⟩ := realize_quadric z hs
  refine ⟨c,hc,distinct_states hc.ne',fun n => ?_⟩
  rw [test, ← sub_eq_zero,he,mul_eq_zero,or_iff_right (pow_ne_zero 2 hc.ne'),prod_eq_zero_iff]
  simp [sub_eq_zero]

end
end Thresholds.Inverse
