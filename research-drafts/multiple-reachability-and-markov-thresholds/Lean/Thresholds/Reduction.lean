import Thresholds.Body

/-!
An integer polynomial in nine nonnegative unknowns, the corresponding
open real chart, and the compact initial set for the fixed matrix.
This proves equivalence of the two existence assertions. Effectiveness
of the semialgebraic description is a separate elimination argument.
-/

namespace Thresholds.Reduction

open Body Concrete ConvexWindows Matrix
noncomputable section

abbrev Equation := MvPolynomial (Fin 9) ℤ

def solvable (F : Equation) := ∃ u : Fin 9 → ℕ, MvPolynomial.eval (fun i => (u i:ℤ)) F = 0

def encode (u : Fin 9 → ℕ) : Fin 9 → ℕ :=
  Fin.induction (12 + u 0) (fun i x => x + 12 + u i.succ)

def decode {α : Type} [Ring α] (x : Fin 9 → α) : Fin 9 → α :=
  Fin.cases (x 0 - 12) (fun i => x i.succ - x i.castSucc - 12)

theorem increasing (u : Fin 9 → ℕ) : StrictMono (encode u) := by
  apply Fin.strictMono_iff_lt_succ.mpr
  intro i
  unfold encode
  rw [Fin.induction_succ]
  omega

theorem inverse (u : Fin 9 → ℕ) :
    decode (fun i => (encode u i:ℤ)) = fun i => (u i:ℤ) := by
  funext i
  induction i using Fin.cases with
  | zero => simp [decode, encode]
  | succ i =>
    simp only [decode, Fin.cases_succ, encode, Fin.induction_succ]
    push_cast
    ring

theorem decode_cast (n : Fin 9 → ℕ) :
    decode (fun i => (n i:ℝ)) = Int.castRingHom ℝ ∘ decode (fun i => (n i:ℤ)) := by
  funext i
  induction i using Fin.cases <;> simp [decode]

theorem continuous_decode : Continuous (decode (α := ℝ)) := by
  apply continuous_pi
  intro i
  induction i using Fin.cases <;> simp [decode] <;> fun_prop

def chart (F : Equation) : Set (Fin 9 → ℝ) :=
  {x | (∀ i, -(1:ℝ)/2 < decode x i) ∧
    |MvPolynomial.eval (decode x) (MvPolynomial.map (Int.castRingHom ℝ) F)| < 1/2}

theorem open_chart (F : Equation) : IsOpen (chart F) := by
  have hl : IsOpen {x : Fin 9 → ℝ | ∀ i, -(1:ℝ)/2 < decode x i} := by
    rw [Set.ofPred_forall]
    exact isOpen_iInter_of_finite fun i =>
      isOpen_lt continuous_const ((continuous_apply i).comp continuous_decode)
  exact hl.inter (isOpen_lt
    (((MvPolynomial.continuous_eval _).comp continuous_decode).abs) continuous_const)

theorem chart_integer (F : Equation) (n : Fin 9 → ℕ) :
    (fun i => (n i:ℝ)) ∈ chart F ↔
    let u := decode (fun i => (n i:ℤ))
    (∀ i, 0 ≤ u i) ∧ MvPolynomial.eval u F = 0 := by
  let u := decode (fun i => (n i:ℤ))
  unfold chart
  rw [Set.mem_ofPred, decode_cast, ← MvPolynomial.map_eval]
  change ((∀ i, -(1:ℝ)/2 < (u i:ℝ)) ∧ |(MvPolynomial.eval u F:ℝ)| < 1/2) ↔
    (∀ i, 0 ≤ u i) ∧ MvPolynomial.eval u F = 0
  constructor
  · rintro ⟨hp,hf⟩
    constructor
    · intro i
      have t : (-1:ℝ) < (u i:ℝ) := by linarith [hp i]
      have e : (-1:ℤ) < u i := by exact_mod_cast t
      omega
    · have t := abs_lt.mp hf
      have lo : (-1:ℝ) < (MvPolynomial.eval u F:ℝ) := by linarith
      have hi : (MvPolynomial.eval u F:ℝ) < 1 := by linarith
      have h1 : (-1:ℤ) < MvPolynomial.eval u F := by exact_mod_cast lo
      have h2 : MvPolynomial.eval u F < 1 := by exact_mod_cast hi
      omega
  · rintro ⟨hp,hf⟩
    refine ⟨fun i => ?_,by rw [hf]; norm_num⟩
    exact lt_of_lt_of_le (by norm_num : -(1:ℝ)/2 < 0) (by exact_mod_cast hp i)

theorem chart_iff (F : Equation) : gridPoint (chart F) ↔ solvable F := by
  constructor
  · rintro ⟨n,_,hn⟩
    obtain ⟨h,hf⟩ := (chart_integer F n).mp hn
    let u := decode (fun i => (n i:ℤ))
    refine ⟨fun i => (u i).toNat,?_⟩
    have e : (fun i => ((u i).toNat:ℤ)) = u := funext fun i => Int.toNat_of_nonneg (h i)
    rw [e]
    exact hf
  · rintro ⟨u,hu⟩
    refine ⟨encode u,(increasing u).injective,(chart_integer F _).mpr ?_⟩
    simp only [inverse]
    exact ⟨fun i => by positivity, hu⟩

def uncertainty (F : Equation) (δ : ℝ) := compactSet (chart F) δ

theorem valid (F : Equation) {δ : ℝ} (hδ : 0 < δ) (ht : δ ≤ 1/760) :
    (uncertainty F δ).Nonempty ∧ IsCompact (uncertainty F δ) ∧ Convex ℝ (uncertainty F δ) ∧
    ∀ μ ∈ uncertainty F δ, (∑ i, μ i) = 1 ∧ ∀ i, 0 < μ i :=
  compact_properties (chart F) hδ ht

theorem equation_iff_nine_visits (F : Equation) {δ : ℝ} (hδ : 0 < δ) :
    solvable F ↔ ∃ μ ∈ uncertainty F δ, ∃ n : Fin 9 → ℕ, Function.Injective n ∧
      ∀ i, 1/20 < (P^(n i) *ᵥ μ) 0 :=
  (chart_iff F).symm.trans (compact_visits (open_chart F) hδ).symm

end
end Thresholds.Reduction
