import PresburgerPowers.Soundness.ReadA
import PresburgerPowers.Builders

/-!
The end of a run determines its initial scale.

All powers here are values, with 1 included. In particular the test for a nonzero
remainder is outside the implication guarded by its leading power. The equivalence
uses only the terminal-state clause of Reid's matrix, before any halting theorem.
-/

open PresburgerPowers
namespace OnePower

variable {a b : ℕ} {M : Machine} {U F A C T D : ℚ}

/-- Two power values in the half-open interval (D/b,D] coincide. -/
theorem leading_unique (hb : 1 < b) {S : ℚ} (hl : Leading b S D) (hr : Leading b T D) :
    S = T := by
  have h : (1 : ℚ) < b := by exact_mod_cast hb
  obtain ⟨⟨i, rfl⟩, h₁, h₂⟩ := hl
  obtain ⟨⟨j, rfl⟩, h₃, h₄⟩ := hr
  rw [← pow_succ'] at h₂ h₄
  have ij := (pow_lt_pow_iff_right₀ h).mp (h₁.trans_lt h₄)
  have ji := (pow_lt_pow_iff_right₀ h).mp (h₃.trans_lt h₂)
  rw [show i = j by omega]

theorem leading_exists (hb : 1 < b) (hd : 1 ≤ D) : ∃ T, Leading b T D := by
  have h : (1 : ℚ) < b := by exact_mod_cast hb
  obtain ⟨i, hi, hi'⟩ := exists_nat_pow_near hd h
  rw [pow_succ'] at hi'
  exact ⟨_, ⟨i, rfl⟩, hi, hi'⟩

theorem one_pow (b : ℕ) : IsPow b 1 := ⟨0, by simp⟩

theorem pow_ge_one (hb : 1 < b) (h : IsPow b U) : 1 ≤ U := by
  obtain ⟨n, rfl⟩ := h
  exact one_le_pow₀ (by exact_mod_cast hb.le)

/-- The gap after the leading digit of A-F has leading digit U / b^(R+2).
The assertion includes its existence, even for b=2. -/
theorem terminal_digit (hb : 1 < b) (hu : IsPow b U) (hf : IsPow b F)
    (hp : PhiAt a b M U F) (ha : IsPow a A) (hc : IsPow b C) (hd : Det a b F A C) :
    Leading b (U / (b : ℚ) ^ (2 + M.R)) (A - F - C) := by
  have h : (1 : ℚ) < b := by exact_mod_cast hb
  have h₂ : (2 : ℚ) ≤ b := by exact_mod_cast (show 2 ≤ b by omega)
  have hp' := hp F C 1 1 1 hf hc (one_pow b) (one_pow b) (one_pow b)
    A 1 ha (one_pow a)
  have hs := hp'.2.1 ⟨rfl, hd⟩
  have he : 3 + M.halt.val = 2 + M.R := by
    have := M.two_le
    simp only [Machine.halt]
    omega
  unfold State S at hs
  rw [he] at hs
  have hu' : IsPow b (U / (b : ℚ) ^ (2 + M.R)) := by
    obtain ⟨n, rfl⟩ := hu
    have hn := (pow_le_pow_iff_right₀ h).mp hp'.1.1
    refine ⟨n - (2 + M.R), ?_⟩
    rw [div_eq_iff (pow_ne_zero _ (by linarith : (b : ℚ) ≠ 0)), ← pow_add,
      Nat.sub_add_cancel hn]
  exact ⟨hu', hs.1, hs.2.trans_le (mul_le_mul_of_nonneg_right h₂
    (le_trans zero_le_one (pow_ge_one hb hu')))⟩

theorem recover (hb : 1 < b) (hu : IsPow b U) (hf : IsPow b F)
    (hp : PhiAt a b M U F) (ha : IsPow a A) (hc : IsPow b C) (hd : Det a b F A C)
    (ht : Leading b T (A - F - C)) : (b : ℚ) ^ (2 + M.R) * T = U := by
  rw [← leading_unique hb (terminal_digit hb hu hf hp ha hc hd) ht]
  exact mul_div_cancel₀ _ (pow_ne_zero _ (by exact_mod_cast (show b ≠ 0 by omega)))

/-- The old matrix reads U,F,Y,C,D1,D2,C2,A,A2, in that order. -/
abbrev MatrixTest := (Fin 9 → ℚ) → Prop

def checkSeven (a b : ℕ) (P : ℚ → Prop) (φ : MatrixTest) (U F : ℚ) : Prop :=
  ∀ y c d e l z w : ℚ,
    IsPow b y → IsPow b c → IsPow b d → IsPow b e → IsPow b l → IsPow a z → IsPow a w →
    P y → P c → P d → P e → P l → P z → P w →
      φ ![U, F, y, c, d, e, l, z, w]

/-- Three extra universal power variables. The test P will be True or an upper bound. -/
def checkTen (a b k : ℕ) (P : ℚ → Prop) (φ : MatrixTest) (F : ℚ) : Prop :=
  ∀ A C T : ℚ, IsPow a A → IsPow b C → IsPow b T → P A → P C → P T → Det a b F A C →
    1 ≤ A - F - C ∧ (T ≤ A - F - C ∧ A - F - C < (b : ℚ) * T →
      checkSeven a b P φ ((b : ℚ) ^ k * T) F)

abbrev unrestricted (_ : ℚ) := True
def one (a b k : ℕ) (φ : MatrixTest) : Prop :=
  ∃ F : ℚ, IsPow b F ∧ checkTen a b k unrestricted φ F

theorem seven_iff :
    checkSeven a b unrestricted (PhiMatrix a b M) U F ↔ PhiAt a b M U F := by
  constructor
  · intro h y c d e l hy hc hd he hl z w hz hw
    exact h y c d e l z w hy hc hd he hl hz hw trivial trivial trivial trivial trivial trivial trivial
  · intro h y c d e l z w hy hc hd he hl hz hw _ _ _ _ _ _ _
    exact h y c d e l hy hc hd he hl z w hz hw

/-- No independence or number-theoretic assumption enters the change of prefix. -/
theorem one_iff_phi (ha : 1 < a) (hb : 1 < b) (M : Machine) :
    one a b (2 + M.R) (PhiMatrix a b M) ↔ Phi a b M := by
  rw [phi_iff_exists_phiAt]
  constructor
  · rintro ⟨F, hf, h⟩
    obtain ⟨⟨A,C⟩, ⟨hA,hC,hdet⟩, -⟩ := read_a ha hb hf
    have hd := (h A C 1 hA hC (one_pow b) trivial trivial trivial hdet).1
    obtain ⟨T,hT,ht⟩ := leading_exists hb hd
    refine ⟨(b : ℚ) ^ (2 + M.R) * T, F, ?_, hf,
      seven_iff.mp ((h A C T hA hC hT trivial trivial trivial hdet).2 ht)⟩
    obtain ⟨n, rfl⟩ := hT
    exact ⟨2 + M.R + n, (pow_add _ _ _).symm⟩
  · rintro ⟨U, F, hu, hf, hp⟩
    refine ⟨F, hf, ?_⟩
    intro A C T hA hC hT _ _ _ hdet
    have hs := terminal_digit hb hu hf hp hA hC hdet
    refine ⟨(pow_ge_one hb hs.1).trans hs.2.1, ?_⟩
    intro ht
    rw [recover hb hu hf hp hA hC hdet ⟨hT, ht⟩]
    exact seven_iff.mpr hp

end OnePower
