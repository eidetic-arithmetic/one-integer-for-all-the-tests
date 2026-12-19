import Thresholds.Observation

/-!
Clear all denominators by polynomial operations. The output equation
has integer coefficients in the nine original state coordinates.
-/

namespace Thresholds.Algebraic
open Matrix Finset MvPolynomial Labels Inverse Observation Reduction
noncomputable section

theorem clear_denominator {σ : Type} (A : Equation) (D : MvPolynomial σ ℤ)
    (V : Index → MvPolynomial σ ℤ) :
    ∃ d : ℕ, ∃ S : MvPolynomial σ ℤ, ∀ x : σ → ℝ, ∀ y : Index → ℝ,
      (∀ i, aeval x (V i) = aeval x D * y i) →
      aeval x S = aeval x D ^ d * aeval y A := by
  induction A using MvPolynomial.induction_on with
  | C a =>
    exact ⟨0,C a,fun x y _ => by simp⟩
  | add p q hp hq =>
    obtain ⟨i,P,hP⟩ := hp
    obtain ⟨j,Q,hQ⟩ := hq
    refine ⟨i+j,D^j * P + D^i * Q,fun x y h => ?_⟩
    rw [map_add,map_mul,map_mul,map_pow,map_pow,hP x y h,hQ x y h,map_add,pow_add]
    ring
  | mul_X p i hp =>
    obtain ⟨d,P,hP⟩ := hp
    refine ⟨d+1,P * V i,fun x y h => ?_⟩
    rw [map_mul,hP x y h,h i,map_mul,aeval_X,pow_succ]
    ring

def denom : Equation := 8 * (X 8)^2

def coefficient (j : ℕ) : Equation := if h : j < 9 then X ⟨j,h⟩ else 0

def numerator : ℕ → Equation
  | 0 => X 7 * X 0 - 8
  | j+1 => 8 * X 8 * coefficient j + X 7 * coefficient (j+1)

def signed (i : Index) : Equation := (-1)^(i.val+1) * numerator (8-i.val)

theorem eval_denom (c : Index → ℝ) : aeval c denom = scale c := by
  rw [denom,scale,lead,map_mul,map_pow,aeval_X]
  norm_num
  rfl

theorem eval_coefficient (c : Index → ℝ) (j : ℕ) :
    aeval c (coefficient j) = (poly c).coeff j := by
  unfold coefficient
  split
  · rename_i h
    rw [aeval_X]
    exact (poly_coeff c ⟨j,h⟩).symm
  · rename_i h
    rw [map_zero]
    exact (Polynomial.coeff_eq_zero_of_natDegree_lt (by
      have hc : (poly c).natDegree ≤ 8 := poly_bound c
      omega)).symm

theorem eval_numerator (c : Index → ℝ) (j : ℕ) :
    aeval c (numerator j) = (obs c).coeff j := by
  have ht : c 8 = lead c := rfl
  have hb : c 7 = second c := rfl
  cases j with
  | zero =>
    have h0 : (poly c).coeff 0 = c 0 := poly_coeff c 0
    rw [numerator,map_sub,map_mul,aeval_X,aeval_X,obs,Polynomial.coeff_sub,
      Polynomial.coeff_add,Polynomial.coeff_C_mul,Polynomial.coeff_C_mul,
      Polynomial.coeff_mul_X_zero,h0,hb]
    norm_num
  | succ j =>
    rw [numerator,map_add,map_mul,map_mul,map_mul,aeval_X,aeval_X,ht,hb,
        eval_coefficient,eval_coefficient,obs,Polynomial.coeff_sub,Polynomial.coeff_add,
        Polynomial.coeff_C_mul,Polynomial.coeff_C_mul,Polynomial.coeff_mul_X]
    norm_num

theorem eval_signed {c z : Index → ℝ}
    (h : obs c = Polynomial.C (scale c) * rootsPoly z) (i : Index) :
    aeval c (signed i) = aeval c denom * Symmetric.elementary z i := by
  rw [signed,map_mul,map_pow,map_neg,map_one,eval_numerator,h,Polynomial.coeff_C_mul,
    eval_denom,Symmetric.vieta]
  ring

theorem algebraic_source (F : Equation) :
    ∃ d : ℕ, ∃ S : Equation, ∀ c z : Index → ℝ,
      obs c = Polynomial.C (scale c) * rootsPoly z →
      aeval c S = (scale c)^d * aeval z (Symmetric.allLabels F) := by
  obtain ⟨A,hA⟩ := Symmetric.eliminate F
  obtain ⟨d,S,hS⟩ := clear_denominator A denom signed
  refine ⟨d,S,fun c z h => ?_⟩
  rw [hS c (Symmetric.elementary z) (eval_signed h),eval_denom,hA]

/-- Nine distinct orbit points of one source state lie on the fixed quadric. -/
def reachable (S : Equation) : Prop :=
  ∃ c : Index → ℝ, aeval c S = 0 ∧ ∃ n : Index → ℕ,
    Function.Injective (fun i => state c (n i)) ∧ ∀ i, hits (state c (n i))

theorem reduction (F : Equation) {S : Equation} {d : ℕ}
    (hS : ∀ c z : Index → ℝ, obs c = Polynomial.C (scale c) * rootsPoly z →
      aeval c S = (scale c)^d * aeval z (Symmetric.allLabels F)) :
    solvable F ↔ reachable S := by
  constructor
  · intro h
    obtain ⟨n,hn,hs,hz⟩ := Symmetric.complete h
    obtain ⟨c,hc,he⟩ := construct hs
    refine ⟨c,by rw [hS _ _ he,hz,mul_zero],n,(distinct_states hc.ne').comp hn,?_⟩
    intro i
    rw [test, ← sub_eq_zero]
    have ht := obs_eval c (n i)
    rw [he,Polynomial.eval_mul,roots_eval,prod_eq_zero (mem_univ i) (by simp),mul_zero] at ht
    linarith
  · rintro ⟨c,hc,n,hin,hv⟩
    have hn : Function.Injective n := fun i j e => hin (congrArg (state c) e)
    obtain ⟨hs,he⟩ := extract hn hv
    rw [hS _ _ he] at hc
    exact Symmetric.sound ((mul_eq_zero.mp hc).resolve_left (pow_ne_zero _ hs))

theorem nine_dimensions (F : Equation) :
    ∃ S : Equation, (solvable F ↔ reachable S) ∧
      ∃ d : ℕ, ∀ c z : Index → ℝ, obs c = Polynomial.C (scale c) * rootsPoly z →
      aeval c S = (scale c)^d * aeval z (Symmetric.allLabels F) := by
  obtain ⟨d,S,hS⟩ := algebraic_source F
  exact ⟨S,reduction _ hS,d,hS⟩

end
end Thresholds.Algebraic
