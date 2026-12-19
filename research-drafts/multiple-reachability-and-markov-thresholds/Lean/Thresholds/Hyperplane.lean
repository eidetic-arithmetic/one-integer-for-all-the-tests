import Thresholds.Algebraic

/-! The monic hyperplane construction with a single algebraic source
equation and a fixed translation in dimension ten. -/

namespace Thresholds.Hyperplane
open Matrix MvPolynomial Inverse Observation Labels Reduction Thresholds.Dynamics Body

noncomputable section
abbrev Source := MvPolynomial (Fin 10) ℤ

def signed (i : Index) : Source := (-1)^(i.val+1) * X ⟨8-i.val,by omega⟩

def guard (A : Equation) : Source := (X 9 - 1)^2 + (bind₁ signed A)^2

theorem guard_zero (A : Equation) (c : Coeff 9) :
    aeval c (guard A) = 0 ↔ lead c = 1 ∧
    aeval (fun i => aeval c (signed i)) A = 0 := by
  have he : c 9 = lead c := rfl
  rw [guard,map_add,map_pow,map_pow,map_sub,aeval_X,map_one,he,aeval_bind₁]
  constructor
  · intro h
    exact ⟨by nlinarith,by nlinarith⟩
  · rintro ⟨h,t⟩
    simp [h,t]

theorem signed_eval {c : Coeff 9} {z : Index → ℝ} (h : poly c = rootsPoly z) :
    (fun i => aeval c (signed i)) = Symmetric.elementary z := by
  funext i
  rw [signed,map_mul,map_pow,map_neg,map_one,aeval_X,Symmetric.vieta,← h]
  rw [← poly_coeff c ⟨8-i.val,by omega⟩]

theorem monic_table (z : Index → ℝ) :
    ∃ c : Coeff 9, lead c = 1 ∧ poly c = rootsPoly z := by
  refine ⟨vector 9 (rootsPoly z),roots_top z,Polynomial.funext fun t => ?_⟩
  rw [poly_eval,vector_eval (roots_degree z).le]

def reachable (S : Source) :=
  ∃ c : Coeff 9, aeval c S = 0 ∧ ∃ n : Index → ℕ,
    Function.Injective (fun i => state c (n i)) ∧ ∀ i, state c (n i) 0 = 0

theorem reduction (F : Equation) (A : Equation)
    (hA : ∀ z : Index → ℝ, aeval (Symmetric.elementary z) A = aeval z (Symmetric.allLabels F)) :
    solvable F ↔ reachable (guard A) := by
  constructor
  · intro h
    obtain ⟨n,hn,_,hz⟩ := Symmetric.complete h
    obtain ⟨c,hc,he⟩ := monic_table (fun i => (n i:ℝ))
    refine ⟨c,(guard_zero _ _).mpr ⟨hc,?_⟩,n,(distinct_states (by rw [hc]; norm_num)).comp hn,?_⟩
    · rw [signed_eval he,hA,hz]
    · intro i
      rw [state,first_coefficient,← poly_eval,he,roots_eval]
      exact Finset.prod_eq_zero (Finset.mem_univ i) (by simp)
  · rintro ⟨c,hc,n,hi,hv⟩
    obtain ⟨ht,ha⟩ := (guard_zero _ _).mp hc
    have hn : Function.Injective (fun i => (n i:ℝ)) :=
      fun i j e => hi (congrArg (state c) (Nat.cast_injective e))
    have hv' (i : Index) : (poly c).eval (n i:ℝ) = 0 := by
      rw [poly_eval,← first_coefficient]
      exact hv i
    have he := interpolate (poly_bound c) hn hv'
    have top : (poly c).coeff 9 = lead c := poly_coeff c (Fin.last 9)
    rw [top,ht,map_one,one_mul] at he
    rw [signed_eval he,hA] at ha
    exact Symmetric.sound ha

theorem ten_dimensions (F : Equation) :
    ∃ A : Equation, (solvable F ↔ reachable (guard A)) ∧
      ∀ z : Index → ℝ, aeval (Symmetric.elementary z) A = aeval z (Symmetric.allLabels F) := by
  obtain ⟨A,hA⟩ := Symmetric.eliminate F
  exact ⟨A,reduction F A hA,hA⟩

end
end Thresholds.Hyperplane
