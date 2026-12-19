import Thresholds.Symmetric

/-! Equality at nine distinct times forces equality of the normalized
observation polynomial, even before assuming the leading coefficient
nonzero. This discharges the exceptional branch of denominator clearing.
-/

namespace Thresholds.Observation
open Polynomial Finset Inverse Labels Thresholds.Dynamics
noncomputable section
variable {k : ℕ}

def poly (c : Coeff k) : Polynomial ℝ := ∑ i, C (c i) * X^i.val

theorem poly_eval (c : Coeff k) (x : ℝ) : (poly c).eval x = value c x := by
  simp only [poly,eval_finsetSum,value,eval_mul,eval_C,eval_pow,eval_X]
  exact sum_congr rfl fun i _ => mul_comm _ _

theorem poly_coeff (c : Coeff k) (i : Fin (k+1)) : (poly c).coeff i.val = c i := by
  rw [poly, finsetSum_coeff]
  simp [← Fin.ext_iff]

theorem poly_bound (c : Coeff k) : (poly c).natDegree ≤ k := by
  apply natDegree_sum_le_of_forall_le
  intro i _
  exact natDegree_mul_le.trans (by simpa using Nat.le_of_lt_succ i.isLt)

theorem interpolate {p : Polynomial ℝ} (hdeg : p.natDegree ≤ 9) {z : Index → ℝ}
    (hz : Function.Injective z) (h : ∀ i, p.eval (z i) = 0) :
    p = C (p.coeff 9) * rootsPoly z := by
  let q := p - C (p.coeff 9) * rootsPoly z
  have hd : q.natDegree ≤ 9 :=
    (natDegree_sub_le _ _).trans
      (max_le hdeg (natDegree_mul_le.trans (by simp [roots_degree])))
  have hq : q.natDegree ≤ 8 := by
    rw [natDegree_le_iff_coeff_eq_zero]
    intro i hi
    by_cases e : i = 9
    · subst i
      have ht : (rootsPoly z).coeff 9 = 1 := roots_top z
      simp [q,coeff_C_mul,ht]
    exact coeff_eq_zero_of_natDegree_lt (by omega)
  have he (i : Index) : q.eval (z i) = 0 := by
    simp only [q,eval_sub,h,eval_mul,roots_eval]
    rw [prod_eq_zero (mem_univ i) (by simp)]
    ring
  exact sub_eq_zero.mp (eq_zero_of_natDegree_lt_card_of_eval_eq_zero q hz he
    (by rw [Fintype.card_fin]; omega))

/-- Eight times the target residual. -/
def obs (c : Coeff 8) : Polynomial ℝ :=
  C (8 * lead c) * (poly c * X) + C (second c) * poly c - C 8

def scale (c : Coeff 8) := 8 * (lead c)^2

theorem obs_eval (c : Coeff 8) (x : ℝ) :
    (obs c).eval x = 8 * (value c x * linear c x - 1) := by
  simp only [obs,eval_sub,eval_C,eval_add,eval_mul,eval_X,poly_eval,linear]
  norm_num
  ring

theorem obs_bound (c : Coeff 8) : (obs c).natDegree ≤ 9 := by
  rw [obs, natDegree_sub_C]
  apply (natDegree_add_le _ _).trans
  have h := poly_bound c
  have h' : (poly c * X).natDegree ≤ 9 :=
    natDegree_mul_le.trans (by rw [natDegree_X]; omega)
  exact max_le (natDegree_mul_le.trans (by rw [natDegree_C, zero_add]; exact h'))
    (natDegree_mul_le.trans (by simpa using Nat.le_succ_of_le h))

theorem obs_lead (c : Coeff 8) : (obs c).coeff 9 = scale c := by
  have ht : (poly c).coeff 8 = lead c := poly_coeff c (Fin.last 8)
  have hz : (poly c).coeff 9 = 0 := coeff_eq_zero_of_natDegree_lt (by
    have := poly_bound c
    omega)
  rw [obs,coeff_sub,coeff_add,coeff_C_mul,coeff_C_mul,coeff_mul_X,ht,hz]
  simp [scale,pow_two,mul_assoc]

theorem obs_not_zero (c : Coeff 8) : obs c ≠ 0 := by
  intro he
  have hs := obs_lead c
  rw [he,coeff_zero,scale] at hs
  have ha : lead c = 0 := by nlinarith
  have ht : (poly c).coeff 7 = second c := poly_coeff c (Fin.last 7).castSucc
  have hb : second c = 0 := by
    have h := congrArg (fun p : Polynomial ℝ => p.coeff 7) he
    simp [obs,ha,coeff_C_mul,ht] at h
    exact h
  simp [obs,ha,hb] at he

theorem extract {c : Coeff 8} {n : Index → ℕ} (hn : Function.Injective n)
    (hv : ∀ i, hits (state c (n i))) :
    scale c ≠ 0 ∧ obs c = C (scale c) * rootsPoly (fun i => (n i:ℝ)) := by
  have hi : Function.Injective (fun i => (n i:ℝ)) :=
    fun i j he => hn (Nat.cast_injective he)
  have hi' (i : Index) : (obs c).eval (n i:ℝ) = 0 := by
    rw [obs_eval,(test _ _).mp (hv i),sub_self,mul_zero]
  have he := interpolate (obs_bound c) hi hi'
  rw [obs_lead] at he
  refine ⟨fun hs => obs_not_zero c ?_,he⟩
  simpa [hs] using he

theorem construct {z : Index → ℝ} (hz : (rootsPoly z).eval (center z) < 0) :
    ∃ c : Coeff 8, 0 < lead c ∧ obs c = C (scale c) * rootsPoly z := by
  obtain ⟨c,hc,he⟩ := realize_quadric z hz
  refine ⟨c,hc,Polynomial.funext fun x => ?_⟩
  rw [obs_eval,he,eval_mul,eval_C,roots_eval,scale]
  ring

end
end Thresholds.Observation
