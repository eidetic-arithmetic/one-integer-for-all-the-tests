import Thresholds.Reduction
import Thresholds.Labels

/-! The finite product over all substitutions and all root labels is
symmetric. Its zeros on integer root tuples encode actual solutions.
The elementary symmetric coordinates are then read off by Viète's formula.
-/

namespace Thresholds.Symmetric
open Finset MvPolynomial Inverse Labels Reduction

noncomputable section
open scoped Classical

def sub (b : Slopes) (c : Offsets) (i : Index) : Equation :=
  C (slope (b i):ℤ) * X i + C ((c i).val:ℤ)

def allLabels (F : Equation) : Equation :=
  ∏ σ : Equiv.Perm Index, rename σ
    (∏ b : Slopes, ∏ c : Offsets, bind₁ (sub b c) F)

theorem symmetric (F : Equation) : IsSymmetric (allLabels F) := by
  intro e
  unfold allLabels
  rw [map_prod]
  refine Fintype.prod_equiv (Equiv.mulLeft e) _ _ ?_
  intro σ
  rw [rename_rename]
  rfl

def rootList (z : Index → ℝ) := univ.val.map z

def elementary (z : Index → ℝ) (i : Index) := (rootList z).esymm (i.val+1)

theorem eliminate (F : Equation) :
    ∃ A : Equation, ∀ z : Index → ℝ,
      aeval (elementary z) A = aeval z (allLabels F) := by
  obtain ⟨A,hA⟩ := esymmAlgHom_fin_surjective ℤ (le_refl 9) ⟨_,symmetric F⟩
  have he : (bind₁ (fun i : Index => esymm Index ℤ (i.val+1))) A = allLabels F := by
    change aeval _ A = _
    rw [← esymmAlgHom_apply,hA]
  refine ⟨A,fun z => ?_⟩
  rw [← he,aeval_bind₁]
  simp only [aeval_esymm_eq_multiset_esymm]
  rfl

theorem vieta (z : Index → ℝ) (i : Index) :
    elementary z i = (-1:ℝ)^(i.val+1) * (rootsPoly z).coeff (8-i.val) := by
  have hc : (rootList z).card = 9 := by simp [rootList,Index]
  have hv := Multiset.prod_X_sub_C_coeff (rootList z) (k := 8-i.val) (by omega)
  have hprod : ((rootList z).map fun x => Polynomial.X - Polynomial.C x).prod =
      rootsPoly z := by
    simp [rootList,rootsPoly,Finset.prod]
  rw [hprod,hc,show 9-(8-i.val) = i.val+1 by omega] at hv
  rw [hv,← mul_assoc,← pow_add,← two_mul, pow_mul, show (-1:ℝ)^2 = 1 by norm_num,
    one_pow,one_mul]
  rfl

def substitute (b : Slopes) (c : Offsets) (n : Index → ℕ)
    (σ : Equiv.Perm Index) (i : Index) := slope (b i) * n (σ i) + (c i).val

theorem eval_nat (F : Equation) (u : Index → ℕ) :
    aeval (fun i => (u i:ℝ)) F = (eval (fun i => (u i:ℤ)) F:ℝ) := by
  have h := eval₂_comp (algebraMap ℤ ℝ) (fun i => (u i:ℤ)) F
  rw [aeval_def]
  simpa only [Function.comp_def, algebraMap_int_eq, Int.coe_castRingHom, Int.cast_natCast]
    using h.symm

theorem at_integer (F : Equation) (n : Index → ℕ) :
    aeval (fun i => (n i:ℝ)) (allLabels F) = 0 ↔
    ∃ σ : Equiv.Perm Index, ∃ b : Slopes, ∃ c : Offsets,
      eval (fun i => (substitute b c n σ i:ℤ)) F = 0 := by
  simp only [allLabels,map_prod,aeval_rename,aeval_bind₁,prod_eq_zero_iff,mem_univ,true_and]
  have h (σ : Equiv.Perm Index) (b : Slopes) (c : Offsets) :
      (fun i => aeval ((fun j => (n j:ℝ)) ∘ σ) (sub b c i)) =
      fun i => (substitute b c n σ i:ℝ) := by
    funext i
    simp [sub,substitute]
  simp only [h,eval_nat,Int.cast_eq_zero]

theorem sound {F : Equation} {n : Index → ℕ}
    (h : aeval (fun i => (n i:ℝ)) (allLabels F) = 0) : solvable F := by
  obtain ⟨σ,b,c,he⟩ := (at_integer F n).mp h
  exact ⟨_,he⟩

theorem complete {F : Equation} (h : solvable F) :
    ∃ n : Index → ℕ, Function.Injective n ∧
      (rootsPoly (fun i => (n i:ℝ))).eval (center (fun i => (n i:ℝ))) < 0 ∧
      aeval (fun i => (n i:ℝ)) (allLabels F) = 0 := by
  obtain ⟨u,hu⟩ := h
  obtain ⟨n,_,hn,hs,b,c,hc⟩ := finite_relabelling u
  refine ⟨n,hn,hs,(at_integer F n).mpr ⟨1,b,c,?_⟩⟩
  have he : substitute b c n 1 = u := funext hc
  rw [he]
  exact hu

end
end Thresholds.Symmetric
