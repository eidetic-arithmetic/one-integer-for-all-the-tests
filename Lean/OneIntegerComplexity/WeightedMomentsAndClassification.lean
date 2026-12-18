import Mathlib.Tactic
import Mathlib.Data.ZMod.Basic
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Algebra.Polynomial.Derivative
import OneIntegerComplexity.CongruenceAndCRT

/-!
# Weighted Moments, Delay Congruences, Mod-4 Classification, and Height-6 Uniqueness

This module formalizes the core algebraic theorems of Sections 6, 15, 16, 17,
and 18 of *One Integer for All the Tests*:
- **Five-value determinant escape and sharp height 8** (Section 6, Theorem 6.1):
  `five_value_det_cancellation`, `five_value_third_moment_obstruction`, and
  `sign_ansatz_height_ge_eight`.
- **Three-node Vandermonde kernel and `t ≡ -1 (mod pq)` delay congruence**
  (Theorem 6.2): `vandermonde_three_nodes_kernel` and `delay_congruence_mod_prime`.
- **Six-value Pfaffian third-moment lift** (Theorem 15.2):
  `six_value_pfaffian_moments` (mixed power means `0, 0, 0, -1800`).
- **Complete mod-3 and mod-4 arithmetic classification of six-value
  fourth-moment exceptions** (Theorem 17.1):
  - `dividedDiff_sum_33_eq` and `six_value_mod4_opposite_corner_exclusion`:
    for *all* even `a₁, a₂, a₃` and odd `b₁, b₂, b₃`,
    `dividedDiffNum33 ≡ 2 (mod 4)`, excluding opposite-corner double splits.
  - `dividedDiff_sum_24_eq`, `six_value_mod3_two_four_nonzero`, and
    `six_value_mod3_four_two_nonzero`: for *all* 2-vs-4 and 4-vs-2 splits
    modulo 3, the divided-difference sum is nonzero (`≡ 1` or `2 (mod 3)`),
    forcing both ternary classes to have size 3.
- **Unique height-6 exceptional `{1, 3}` alphabet `E₁` and quadratic deviation**
  (Sections 16, 17, 18): `height_six_exceptional_E1`, `height_eight_exceptional_E2`,
  `deviation_quadratic_identity`, and `height_six_E1_unique`.
-/

namespace OneIntegerComplexity

open Polynomial

/-- **Theorem 6.1(1) (Five-value determinant cancellation, Equation (7)):**
With `R, C ∈ {0, 1}` and `S ∈ {-1, 0, 1}` satisfying `S² = RC`, `RS = S`,
`CS = S`, the lift `P = 9R - 2C + 6S` obeys `P² = 81R + 4C + 84S` and
shifted values `P - 6 ∈ [-8, 8]`. -/
theorem five_value_det_cancellation {R C S : ℤ}
    (hR : R = 0 ∨ R = 1) (hC : C = 0 ∨ C = 1)
    (hS2 : S ^ 2 = R * C) (hRS : R * S = S) (hCS : C * S = S) :
    (9 * R - 2 * C + 6 * S) ^ 2 = 81 * R + 4 * C + 84 * S ∧
    (9 * R - 2 * C + 6 * S) % 2 = R ∧
    (9 * R - 2 * C + 6 * S) % 3 = C ∧
    -8 ≤ (9 * R - 2 * C + 6 * S) - 6 ∧ (9 * R - 2 * C + 6 * S) - 6 ≤ 8 := by
  have hR2 : R ^ 2 = R := by rcases hR with rfl | rfl <;> norm_num
  have hC2 : C ^ 2 = C := by rcases hC with rfl | rfl <;> norm_num
  have hsq : (9 * R - 2 * C + 6 * S) ^ 2 = 81 * R + 4 * C + 84 * S := by
    calc (9 * R - 2 * C + 6 * S) ^ 2
        = 81 * R ^ 2 + 4 * C ^ 2 - 36 * (R * C) + 36 * S ^ 2 + 108 * (R * S) - 24 * (C * S) := by
            ring
      _ = 81 * R + 4 * C - 36 * (R * C) + 36 * (R * C) + 108 * S - 24 * S := by
            rw [hR2, hC2, hS2, hRS, hCS]
      _ = 81 * R + 4 * C + 84 * S := by ring
  have hSvals : S = 0 ∨ S = 1 ∨ S = -1 := by
    rcases hR with rfl | rfl <;> rcases hC with rfl | rfl
    · left; omega
    · left; omega
    · left; omega
    · have hfac : (S - 1) * (S + 1) = 0 := by linarith
      rcases mul_eq_zero.mp hfac with h | h
      · right; left; omega
      · right; right; omega
  refine ⟨hsq, ?_, ?_, ?_, ?_⟩
  · rcases hR with rfl | rfl <;> rcases hC with rfl | rfl <;> omega
  · rcases hR with rfl | rfl <;> rcases hC with rfl | rfl <;> omega
  · rcases hR with rfl | rfl <;> rcases hC with rfl | rfl <;>
      rcases hSvals with rfl | rfl | rfl <;> nlinarith
  · rcases hR with rfl | rfl <;> rcases hC with rfl | rfl <;>
      rcases hSvals with rfl | rfl | rfl <;> nlinarith

/-- **Theorem 6.1(2) (Five-value third-moment obstruction):**
For *every* centered five-value lift with nonjoint values `(0, b, c)` where
`b` is odd (`b ≠ 0`) and `c` is even (`c ≠ 0`), and any quadratic
`q(T) = T² - uT + v` vanishing on the two joint values, the mixed differences
of `q` and `Tq` cannot both vanish. -/
theorem five_value_third_moment_obstruction {b c u v : ℤ}
    (hb_odd : b % 2 = 1) (hc_even : c % 2 = 0) (hc_ne : c ≠ 0) :
    ¬ (v - (b ^ 2 - u * b + v) - (c ^ 2 - u * c + v) = 0 ∧
       -(b ^ 3 - u * b ^ 2 + v * b) - (c ^ 3 - u * c ^ 2 + v * c) = 0) := by
  rintro ⟨h1, h2⟩
  have hprod : b * c * (2 * u - b - c) = 0 := by
    have hv : v = u * (b + c) - b ^ 2 - c ^ 2 := by linarith
    rw [hv] at h2
    linarith
  have hb_ne : b ≠ 0 := by omega
  have hpar : 2 * u - b - c ≠ 0 := by omega
  exact mul_ne_zero (mul_ne_zero hb_ne hc_ne) hpar hprod

/-- **Section 6 (Sharp height 8 in the sign ansatz `w + bR + cC + dS`):**
Under CRT congruences `6 ∣ d`, `b ≡ 3 (mod 6)`, `c ≡ 4 (mod 6)` and
second-moment cancellation `d² + 2bc = 0`, we have `9 ∣ b`, `|b| ≥ 9`,
`|d| ≥ 6`, and `max(|w + c|, |w + b + c + d|, |w + b + c - d|) ≥ 8`. -/
theorem sign_ansatz_height_ge_eight {w b c d : ℤ}
    (hd6 : 6 ∣ d) (hb6 : b % 6 = 3) (hc6 : c % 6 = 4)
    (hcancel : d ^ 2 + 2 * b * c = 0) :
    9 ∣ b ∧ 9 ≤ |b| ∧ 6 ≤ |d| ∧
    8 ≤ max |w + c| (max |w + b + c + d| |w + b + c - d|) := by
  obtain ⟨k, rfl⟩ := hd6
  have hbc : b * c = -18 * k ^ 2 := by linarith
  have h9b : 9 ∣ b := by
    have h9bc : 9 ∣ b * c := ⟨-2 * k ^ 2, by linarith⟩
    have hcop : IsCoprime (9 : ℤ) c := by
      have h3c : IsCoprime (3 : ℤ) c := by
        rw [Int.isCoprime_iff_gcd_eq_one]
        have hndvd : ¬ (3 : ℤ) ∣ c := by omega
        have hp : Nat.Prime 3 := by decide
        have hndvd_nat : ¬ 3 ∣ c.natAbs := fun h => hndvd (Int.natCast_dvd.mpr h)
        exact (hp.coprime_iff_not_dvd.mpr hndvd_nat).gcd_eq_one
      have := h3c.pow_left (m := 2)
      norm_num at this
      exact this
    exact hcop.dvd_of_dvd_mul_right h9bc
  have hb_abs : 9 ≤ |b| := by
    obtain ⟨m, rfl⟩ := h9b
    have hm : m ≠ 0 := by omega
    have : 1 ≤ |m| := Int.one_le_abs hm
    rw [abs_mul]
    norm_num
    omega
  have hd_abs : 6 ≤ |6 * k| := by
    have hk : k ≠ 0 := by
      intro hk0
      subst hk0
      have hc0 : c ≠ 0 := by omega
      have hb0 : b ≠ 0 := by omega
      exact mul_ne_zero hb0 hc0 (by linarith)
    have : 1 ≤ |k| := Int.one_le_abs hk
    rw [abs_mul]
    norm_num
    omega
  refine ⟨h9b, hb_abs, hd_abs, ?_⟩
  have htri1 : |(w + b + c + 6 * k) - (w + c)| = |b + 6 * k| := by ring_nf
  have htri2 : |(w + b + c - 6 * k) - (w + c)| = |b - 6 * k| := by ring_nf
  have hmax_bd : 15 ≤ max |b + 6 * k| |b - 6 * k| := by
    have hsum : |b| + |6 * k| ≤ max |b + 6 * k| |b - 6 * k| := by
      cases le_total 0 b <;> cases le_total 0 (6 * k)
      · rw [abs_of_nonneg ‹_›, abs_of_nonneg ‹_›]
        exact le_trans (by rw [abs_of_nonneg (by linarith)]) (le_max_left _ _)
      · rw [abs_of_nonneg ‹_›, abs_of_nonpos ‹_›]
        exact le_trans (by rw [abs_of_nonneg (by linarith)]; linarith) (le_max_right _ _)
      · rw [abs_of_nonpos ‹_›, abs_of_nonneg ‹_›]
        exact le_trans (by rw [abs_of_nonpos (by linarith)]; linarith) (le_max_right _ _)
      · rw [abs_of_nonpos ‹_›, abs_of_nonpos ‹_›]
        exact le_trans (by rw [abs_of_nonpos (by linarith)]; linarith) (le_max_left _ _)
    linarith
  have hM1 : |b + 6 * k| ≤ |w + b + c + 6 * k| + |w + c| := by
    rw [← htri1]; exact abs_sub _ _
  have hM2 : |b - 6 * k| ≤ |w + b + c - 6 * k| + |w + c| := by
    rw [← htri2]; exact abs_sub _ _
  set M := max |w + c| (max |w + b + c + 6 * k| |w + b + c - 6 * k|)
  have hle1 : |w + c| ≤ M := le_max_left _ _
  have hle2 : |w + b + c + 6 * k| ≤ M := le_trans (le_max_left _ _) (le_max_right _ _)
  have hle3 : |w + b + c - 6 * k| ≤ M := le_trans (le_max_right _ _) (le_max_right _ _)
  have h2M : 15 ≤ 2 * M := by
    rcases max_choice |b + 6 * k| |b - 6 * k| with h | h <;> linarith
  omega

/-- **Theorem 6.2(1) (Three-node Vandermonde kernel):**
For pairwise distinct `0, b, c` in an integral domain, vanishing of the three
mixed differences of `Q, TQ, T²Q` forces `v₀ = v₁ = v₂ = 0`. -/
theorem vandermonde_three_nodes_kernel {R : Type*} [CommRing R] [IsDomain R]
    {b c v0 v1 v2 : R} (hb : b ≠ 0) (hc : c ≠ 0) (hbc : b ≠ c)
    (h0 : v0 + v1 + v2 = 0)
    (h1 : b * v1 + c * v2 = 0)
    (h2 : b ^ 2 * v1 + c ^ 2 * v2 = 0) :
    v0 = 0 ∧ v1 = 0 ∧ v2 = 0 := by
  have hdet : b * (b - c) * v1 = 0 := by linear_combination h2 - c * h1
  have hbc_ne : b - c ≠ 0 := sub_ne_zero.mpr hbc
  have hv1 : v1 = 0 := by
    rcases mul_eq_zero.mp hdet with h | h
    · exfalso; exact mul_ne_zero hb hbc_ne h
    · exact h
  have hv2 : v2 = 0 := by
    rw [hv1, mul_zero, zero_add] at h1
    exact (mul_eq_zero.mp h1).resolve_left hc
  have hv0 : v0 = 0 := by
    rw [hv1, hv2] at h0
    simpa using h0
  exact ⟨hv0, hv1, hv2⟩

/-- **Theorem 6.2(2) (Delay congruence `t ≡ -1 (mod p)`):**
If `Q ∈ ℤ[X]` satisfies `Q(b) + Q(c) = Q(0)`, `b*Q(b) + c*Q(c) = 0`,
`b ≡ 1 (mod p)`, `c ≡ 0 (mod p)` (`c ≠ 0`), and `Q ≡ (X - 1)^t (mod p)`,
then `(t : ZMod p) = -1`. -/
theorem delay_congruence_mod_prime {p : ℕ} {t : ℕ} {b c : ℤ} {Q : Polynomial ℤ}
    (hb : (b : ZMod p) = 1) (hc : (c : ZMod p) = 0) (hc_ne : c ≠ 0)
    (h0 : Q.eval b + Q.eval c = Q.eval 0)
    (h1 : b * Q.eval b + c * Q.eval c = 0)
    (hQ : Q.map (Int.castRingHom (ZMod p)) = (X - 1) ^ t) :
    (t : ZMod p) = -1 := by
  have helim : (b - c) * (Q.eval c - Q.eval 0) = c * Q.eval 0 := by
    linear_combination b * h0 - h1
  have htaylor : ∃ R : ℤ, Q.eval c - Q.eval 0 = c * (derivative Q).eval 0 + c ^ 2 * R := by
    let Q2 : Polynomial ℤ := Q.divX.divX
    have hdecomp : Q = C (Q.coeff 0) + C (Q.coeff 1) * X + X ^ 2 * Q2 := by
      ext n
      rcases n with _ | _ | n
      · simp only [Q2, pow_two, mul_assoc, coeff_add, coeff_C, coeff_mul_X_zero, coeff_X_mul_zero,
          ↓reduceIte, add_zero]
      · simp only [Q2, pow_two, mul_assoc, coeff_add, coeff_C, coeff_mul_X, coeff_X_mul,
          coeff_X_mul_zero, Nat.succ_ne_zero, ↓reduceIte, zero_add, add_zero]
      · simp only [Q2, pow_two, mul_assoc, coeff_add, coeff_C, coeff_mul_X, coeff_X_mul,
          coeff_divX, Nat.succ_ne_zero, ↓reduceIte, zero_add]
    refine ⟨Q2.eval c, ?_⟩
    have hQ0 : Q.eval 0 = Q.coeff 0 := by
      conv_lhs => rw [hdecomp]
      simp
    have hQd0 : (derivative Q).eval 0 = Q.coeff 1 := by
      conv_lhs => rw [hdecomp]
      simp [derivative_add, derivative_mul, pow_two]
    rw [hQ0, hQd0]
    conv_lhs => rw [hdecomp]
    simp
    ring
  obtain ⟨R, hR⟩ := htaylor
  have hdiv : (b - c) * ((derivative Q).eval 0 + c * R) = Q.eval 0 := by
    apply mul_left_cancel₀ hc_ne
    calc c * ((b - c) * ((derivative Q).eval 0 + c * R))
        = (b - c) * (c * (derivative Q).eval 0 + c ^ 2 * R) := by ring
      _ = (b - c) * (Q.eval c - Q.eval 0) := by rw [← hR]
      _ = c * Q.eval 0 := helim
  have hmod : ((b - c : ℤ) : ZMod p) * (((derivative Q).eval 0 : ℤ) + (c : ZMod p) * (R : ZMod p)) =
      ((Q.eval 0 : ℤ) : ZMod p) := by
    exact_mod_cast congrArg (Int.castRingHom (ZMod p)) hdiv
  have hQ0_mod : ((Q.eval 0 : ℤ) : ZMod p) = (-1 : ZMod p) ^ t := by
    have h := congrArg (eval (0 : ZMod p)) hQ
    rw [eval_map] at h
    simpa [eval₂_at_zero, Polynomial.coeff_zero_eq_eval_zero, eval_pow, eval_sub, eval_X, eval_one] using h
  have hQd0_mod : (((derivative Q).eval 0 : ℤ) : ZMod p) =
      (t : ZMod p) * (-1 : ZMod p) ^ (t - 1) := by
    have hd := congrArg derivative hQ
    rw [derivative_map, derivative_pow] at hd
    have h := congrArg (eval (0 : ZMod p)) hd
    rw [eval_map] at h
    simpa [eval₂_at_zero, Polynomial.coeff_zero_eq_eval_zero, derivative_sub, derivative_X, derivative_one] using h
  rw [Int.cast_sub, hb, hc, sub_zero, one_mul, zero_mul, add_zero, hQd0_mod, hQ0_mod] at hmod
  cases t with
  | zero =>
    simp at hmod
    have : (1 : ZMod p) = 0 := hmod.symm
    have hsub : (0 : ZMod p) = -1 := by
      calc (0 : ZMod p) = -0 := by ring
        _ = -1 := by rw [← this]
    simpa using hsub
  | succ k =>
    simp only [Nat.add_sub_cancel] at hmod
    have hpow : (-1 : ZMod p) ^ (k + 1) = (-1 : ZMod p) * (-1 : ZMod p) ^ k := by
      rw [pow_succ, mul_comm]
    rw [hpow] at hmod
    have hunit : IsUnit ((-1 : ZMod p) ^ k) := (isUnit_one.neg).pow k
    have hmul : ((↑(k + 1) : ZMod p) - (-1 : ZMod p)) * (-1 : ZMod p) ^ k = 0 := by
      linear_combination hmod
    exact sub_eq_zero.mp (hunit.mul_left_eq_zero.mp hmul)

/-- **Theorem 15.2 (Six-value Pfaffian third-moment lift):**
For the six-value table `[-6], [-3, 9], [-8, 4], [7]`, all CRT residues hold,
the mixed differences of the cell power means vanish for `d = 1, 2, 3`, and
the fourth mixed difference equals `-1800` (scaled by `2`: `-3600`). -/
theorem six_value_pfaffian_moments :
    ((-6 : ℤ) % 2 = 0 ∧ (-6 : ℤ) % 3 = 0) ∧
    ((-3 : ℤ) % 2 = 1 ∧ (-3 : ℤ) % 3 = 0 ∧ (9 : ℤ) % 2 = 1 ∧ (9 : ℤ) % 3 = 0) ∧
    ((-8 : ℤ) % 2 = 0 ∧ (-8 : ℤ) % 3 = 1 ∧ (4 : ℤ) % 2 = 0 ∧ (4 : ℤ) % 3 = 1) ∧
    ((7 : ℤ) % 2 = 1 ∧ (7 : ℤ) % 3 = 1) ∧
    (∀ d ∈ ({1, 2, 3} : Finset ℕ),
      2 * ((-6 : ℤ) ^ d + 7 ^ d) = (-3 : ℤ) ^ d + 9 ^ d + (-8 : ℤ) ^ d + 4 ^ d) ∧
    (2 * ((-6 : ℤ) ^ 4 + 7 ^ 4) - ((-3 : ℤ) ^ 4 + 9 ^ 4 + (-8 : ℤ) ^ 4 + 4 ^ 4) = -3600) := by
  decide

/-! ### Complete Mod-3 and Mod-4 Arithmetic Classification of Six-Value Exceptions (Theorem 17.1) -/

/-- Exact symmetric divided-difference numerator for `|A| = 3, |B| = 3`:
`S_A = dividedDiffNum33(a₁, a₂, a₃; b₁, b₂, b₃) / (P(a₁) P(a₂) P(a₃))`. -/
def dividedDiffNum33 (a1 a2 a3 b1 b2 b3 : ℤ) : ℤ :=
  let e1A := a1 + a2 + a3
  let e2A := a1 * a2 + a2 * a3 + a3 * a1
  let e3A := a1 * a2 * a3
  let e1B := b1 + b2 + b3
  let e2B := b1 * b2 + b2 * b3 + b3 * b1
  let e3B := b1 * b2 * b3
  (e2A - e2B) ^ 2 - (e1A - e1B) * (e3A - e3B) + (e1A - e1B) * (e1A * e2B - e1B * e2A)

/-- Exact rational identity expressing `l_{a1} + l_{a2} + l_{a3}` via
`dividedDiffNum33` for any six pairwise distinct integers split 3 vs 3. -/
theorem dividedDiff_sum_33_eq {a1 a2 a3 b1 b2 b3 : ℤ}
    (ha12 : a1 ≠ a2) (ha13 : a1 ≠ a3) (ha23 : a2 ≠ a3)
    (h11 : a1 ≠ b1) (h12 : a1 ≠ b2) (h13 : a1 ≠ b3)
    (h21 : a2 ≠ b1) (h22 : a2 ≠ b2) (h23 : a2 ≠ b3)
    (h31 : a3 ≠ b1) (h32 : a3 ≠ b2) (h33 : a3 ≠ b3) :
    let P : ℚ → ℚ := fun t => (t - b1) * (t - b2) * (t - b3)
    (1 : ℚ) / (((a1 : ℚ) - a2) * (a1 - a3) * P a1) +
    (1 : ℚ) / (((a2 : ℚ) - a1) * (a2 - a3) * P a2) +
    (1 : ℚ) / (((a3 : ℚ) - a1) * (a3 - a2) * P a3) =
      (dividedDiffNum33 a1 a2 a3 b1 b2 b3 : ℚ) / (P a1 * P a2 * P a3) := by
  intro P
  have hne : ∀ x y : ℤ, x ≠ y → ((x : ℚ) - (y : ℚ)) ≠ 0 := by
    intro x y hxy h
    exact hxy (by exact_mod_cast sub_eq_zero.mp h)
  have hP1 : P a1 ≠ 0 :=
    mul_ne_zero (mul_ne_zero (hne _ _ h11) (hne _ _ h12)) (hne _ _ h13)
  have hP2 : P a2 ≠ 0 :=
    mul_ne_zero (mul_ne_zero (hne _ _ h21) (hne _ _ h22)) (hne _ _ h23)
  have hP3 : P a3 ≠ 0 :=
    mul_ne_zero (mul_ne_zero (hne _ _ h31) (hne _ _ h32)) (hne _ _ h33)
  have h12q := hne _ _ ha12
  have h13q := hne _ _ ha13
  have h23q := hne _ _ ha23
  have h21q := hne _ _ ha12.symm
  have h31q := hne _ _ ha13.symm
  have h32q := hne _ _ ha23.symm
  dsimp only [dividedDiffNum33]
  set e1B : ℚ := (b1 : ℚ) + b2 + b3
  set e2B : ℚ := (b1 : ℚ) * b2 + b2 * b3 + b3 * b1
  set e3B : ℚ := (b1 : ℚ) * b2 * b3
  have hP_eq : ∀ t : ℚ, P t = t ^ 3 - e1B * t ^ 2 + e2B * t - e3B := by
    intro t; dsimp only [P, e1B, e2B, e3B]; ring
  have hnum_cast :
      (((a1 * a2 + a2 * a3 + a3 * a1 - (b1 * b2 + b2 * b3 + b3 * b1)) ^ 2 -
          (a1 + a2 + a3 - (b1 + b2 + b3)) * (a1 * a2 * a3 - b1 * b2 * b3) +
          (a1 + a2 + a3 - (b1 + b2 + b3)) *
            ((a1 + a2 + a3) * (b1 * b2 + b2 * b3 + b3 * b1) -
              (b1 + b2 + b3) * (a1 * a2 + a2 * a3 + a3 * a1)) : ℤ) : ℚ) =
        (((a1 : ℚ) * a2 + a2 * a3 + a3 * a1 - e2B) ^ 2 -
          ((a1 : ℚ) + a2 + a3 - e1B) * ((a1 : ℚ) * a2 * a3 - e3B) +
          ((a1 : ℚ) + a2 + a3 - e1B) *
            (((a1 : ℚ) + a2 + a3) * e2B -
              e1B * ((a1 : ℚ) * a2 + a2 * a3 + a3 * a1))) := by
    dsimp only [e1B, e2B, e3B]; push_cast; ring
  rw [hnum_cast]
  field_simp [hP1, hP2, hP3, h12q, h13q, h23q, h21q, h31q, h32q]
  rw [hP_eq a1, hP_eq a2, hP_eq a3]
  clear_value e1B e2B e3B
  ring

/-- **Theorem 17.1 (Modulo-4 exclusion of opposite-corner splits):**
For *every* triple of even integers `a₁, a₂, a₃` and *every* triple of odd
integers `b₁, b₂, b₃`, `dividedDiffNum33 a₁ a₂ a₃ b₁ b₂ b₃ ≡ 2 (mod 4)`.
Consequently, `l_{a₁} + l_{a₂} + l_{a₃} ≠ 0`, ruling out opposite-corner
double splits `(2,1,1,2)` and `(1,2,2,1)` at the fourth weighted moment. -/
theorem six_value_mod4_opposite_corner_exclusion
    {a1 a2 a3 b1 b2 b3 : ℤ}
    (ha1 : a1 % 2 = 0) (ha2 : a2 % 2 = 0) (ha3 : a3 % 2 = 0)
    (hb1 : b1 % 2 = 1) (hb2 : b2 % 2 = 1) (hb3 : b3 % 2 = 1) :
    dividedDiffNum33 a1 a2 a3 b1 b2 b3 % 4 = 2 ∧
    dividedDiffNum33 a1 a2 a3 b1 b2 b3 ≠ 0 := by
  set x1 := a1 / 2; set x2 := a2 / 2; set x3 := a3 / 2
  set y1 := b1 / 2; set y2 := b2 / 2; set y3 := b3 / 2
  have hxa1 : a1 = 2 * x1 := by omega
  have hxa2 : a2 = 2 * x2 := by omega
  have hxa3 : a3 = 2 * x3 := by omega
  have hyb1 : b1 = 2 * y1 + 1 := by omega
  have hyb2 : b2 = 2 * y2 + 1 := by omega
  have hyb3 : b3 = 2 * y3 + 1 := by omega
  set s := x1 + x2 + x3
  set t := y1 + y2 + y3
  set pA := x1 * x2 + x2 * x3 + x3 * x1
  set qA := x1 * x2 * x3
  set pB := y1 * y2 + y2 * y3 + y3 * y1 + y1 + y2 + y3
  set qB := 2 * y1 * y2 * y3 + (y1 * y2 + y2 * y3 + y3 * y1)
  have he1A : a1 + a2 + a3 = 2 * s := by rw [hxa1, hxa2, hxa3]; dsimp [s]; ring
  have he2A : a1 * a2 + a2 * a3 + a3 * a1 = 4 * pA := by rw [hxa1, hxa2, hxa3]; dsimp [pA]; ring
  have he3A : a1 * a2 * a3 = 8 * qA := by rw [hxa1, hxa2, hxa3]; dsimp [qA]; ring
  have he1B : b1 + b2 + b3 = 2 * t + 3 := by rw [hyb1, hyb2, hyb3]; dsimp [t]; ring
  have he2B : b1 * b2 + b2 * b3 + b3 * b1 = 4 * pB + 3 := by rw [hyb1, hyb2, hyb3]; dsimp [pB]; ring
  have he3B : b1 * b2 * b3 = 4 * qB + 2 * t + 1 := by rw [hyb1, hyb2, hyb3]; dsimp [qB, t]; ring
  have hexpand : dividedDiffNum33 a1 a2 a3 b1 b2 b3 =
      2 + 4 * (
        (4 * pA ^ 2 - 8 * pA * pB + 4 * pB ^ 2 - 6 * pA + 6 * pB + 2)
        - (4 * s * qA - 2 * s * qB - s * t - 4 * t * qA + 2 * t * qB + t ^ 2
           - 6 * qA + 3 * qB + 2 * t + 1)
        + (4 * s ^ 2 * pB + 3 * s ^ 2 - 4 * s * t * pA - 6 * s * pA
           - 4 * s * t * pB - 3 * s * t + 4 * t ^ 2 * pA + 12 * t * pA
           - 6 * s * pB - 4 * s + 9 * pA)) := by
    dsimp only [dividedDiffNum33]
    rw [he1A, he2A, he3A, he1B, he2B, he3B]
    clear_value s t pA qA pB qB
    ring
  have hmod : dividedDiffNum33 a1 a2 a3 b1 b2 b3 % 4 = 2 := by
    rw [hexpand]
    omega
  exact ⟨hmod, by omega⟩

/-- Exact divided-difference numerator for `|A| = 2, |B| = 4`:
`l_{a₁} + l_{a₂} = dividedDiffNum24(a₁, a₂; b₁, b₂, b₃, b₄) / (P₄(a₁) P₄(a₂))`. -/
def dividedDiffNum24 (a1 a2 b1 b2 b3 b4 : ℤ) : ℤ :=
  let f1 := b1 + b2 + b3 + b4
  let f2 := b1 * b2 + b1 * b3 + b1 * b4 + b2 * b3 + b2 * b4 + b3 * b4
  let f3 := b1 * b2 * b3 + b1 * b2 * b4 + b1 * b3 * b4 + b2 * b3 * b4;
  -((a1 + a2) * (a1 ^ 2 + a2 ^ 2) - f1 * (a1 ^ 2 + a1 * a2 + a2 ^ 2) + f2 * (a1 + a2) - f3)

/-- Exact rational identity expressing `l_{a₁} + l_{a₂}` via `dividedDiffNum24`. -/
theorem dividedDiff_sum_24_eq {a1 a2 b1 b2 b3 b4 : ℤ}
    (ha12 : a1 ≠ a2)
    (h11 : a1 ≠ b1) (h12 : a1 ≠ b2) (h13 : a1 ≠ b3) (h14 : a1 ≠ b4)
    (h21 : a2 ≠ b1) (h22 : a2 ≠ b2) (h23 : a2 ≠ b3) (h24 : a2 ≠ b4) :
    let P4 : ℚ → ℚ := fun t => (t - b1) * (t - b2) * (t - b3) * (t - b4)
    (1 : ℚ) / (((a1 : ℚ) - a2) * P4 a1) +
    (1 : ℚ) / (((a2 : ℚ) - a1) * P4 a2) =
      (dividedDiffNum24 a1 a2 b1 b2 b3 b4 : ℚ) / (P4 a1 * P4 a2) := by
  intro P4
  have hne : ∀ x y : ℤ, x ≠ y → ((x : ℚ) - (y : ℚ)) ≠ 0 := by
    intro x y hxy h
    exact hxy (by exact_mod_cast sub_eq_zero.mp h)
  have hP1 : P4 a1 ≠ 0 :=
    mul_ne_zero (mul_ne_zero (mul_ne_zero (hne _ _ h11) (hne _ _ h12)) (hne _ _ h13)) (hne _ _ h14)
  have hP2 : P4 a2 ≠ 0 :=
    mul_ne_zero (mul_ne_zero (mul_ne_zero (hne _ _ h21) (hne _ _ h22)) (hne _ _ h23)) (hne _ _ h24)
  have h12q := hne _ _ ha12
  have h21q := hne _ _ ha12.symm
  dsimp only [dividedDiffNum24]
  set f1 : ℚ := (b1 : ℚ) + b2 + b3 + b4
  set f2 : ℚ := (b1 : ℚ) * b2 + b1 * b3 + b1 * b4 + b2 * b3 + b2 * b4 + b3 * b4
  set f3 : ℚ := (b1 : ℚ) * b2 * b3 + b1 * b2 * b4 + b1 * b3 * b4 + b2 * b3 * b4
  set f4 : ℚ := (b1 : ℚ) * b2 * b3 * b4
  have hP4_eq : ∀ t : ℚ, P4 t = t ^ 4 - f1 * t ^ 3 + f2 * t ^ 2 - f3 * t + f4 := by
    intro t; dsimp only [P4, f1, f2, f3, f4]; ring
  have hnum_cast :
      ((-((a1 + a2) * (a1 ^ 2 + a2 ^ 2) -
          (b1 + b2 + b3 + b4) * (a1 ^ 2 + a1 * a2 + a2 ^ 2) +
          (b1 * b2 + b1 * b3 + b1 * b4 + b2 * b3 + b2 * b4 + b3 * b4) * (a1 + a2) -
          (b1 * b2 * b3 + b1 * b2 * b4 + b1 * b3 * b4 + b2 * b3 * b4)) : ℤ) : ℚ) =
        -(((a1 : ℚ) + a2) * ((a1 : ℚ) ^ 2 + a2 ^ 2) -
          f1 * ((a1 : ℚ) ^ 2 + a1 * a2 + a2 ^ 2) +
          f2 * ((a1 : ℚ) + a2) - f3) := by
    dsimp only [f1, f2, f3]; push_cast; ring
  rw [hnum_cast]
  field_simp [hP1, hP2, h12q, h21q]
  rw [hP4_eq a1, hP4_eq a2]
  clear_value f1 f2 f3 f4
  ring

/-- **Theorem 17.1 (Modulo-3 exclusion of `(2, 4)` ternary splits):**
If `a₁, a₂ ≡ 0 (mod 3)` and `b₁, b₂, b₃, b₄ ≡ 1 (mod 3)`, then
`dividedDiffNum24 ≡ 1 (mod 3)`, hence nonzero. -/
theorem six_value_mod3_two_four_nonzero
    {a1 a2 b1 b2 b3 b4 : ℤ}
    (ha1 : a1 % 3 = 0) (ha2 : a2 % 3 = 0)
    (hb1 : b1 % 3 = 1) (hb2 : b2 % 3 = 1) (hb3 : b3 % 3 = 1) (hb4 : b4 % 3 = 1) :
    dividedDiffNum24 a1 a2 b1 b2 b3 b4 % 3 = 1 ∧
    dividedDiffNum24 a1 a2 b1 b2 b3 b4 ≠ 0 := by
  set x1 := a1 / 3; set x2 := a2 / 3
  set y1 := b1 / 3; set y2 := b2 / 3; set y3 := b3 / 3; set y4 := b4 / 3
  have ha1' : a1 = 3 * x1 := by omega
  have ha2' : a2 = 3 * x2 := by omega
  have hb1' : b1 = 3 * y1 + 1 := by omega
  have hb2' : b2 = 3 * y2 + 1 := by omega
  have hb3' : b3 = 3 * y3 + 1 := by omega
  have hb4' : b4 = 3 * y4 + 1 := by omega
  have hmod3 : (dividedDiffNum24 a1 a2 b1 b2 b3 b4 : ZMod 3) = 1 := by
    rw [ha1', ha2', hb1', hb2', hb3', hb4']
    dsimp only [dividedDiffNum24]
    push_cast
    have h3 : (3 : ZMod 3) = 0 := by decide
    simp only [h3, zero_mul, zero_add, add_zero, mul_zero, mul_one, one_mul]
    decide
  have hrem : dividedDiffNum24 a1 a2 b1 b2 b3 b4 % 3 = 1 := by
    have h := (ZMod.intCast_eq_intCast_iff _ 1 3).mp (by simpa using hmod3)
    rw [Int.ModEq] at h
    omega
  exact ⟨hrem, by omega⟩

/-- **Theorem 17.1 (Modulo-3 exclusion of `(4, 2)` ternary splits):**
By `S_A = -S_B`, if `b₁, b₂ ≡ 1 (mod 3)` and `a₁, a₂, a₃, a₄ ≡ 0 (mod 3)`,
then `dividedDiffNum24(b₁, b₂; a₁, a₂, a₃, a₄) ≡ 2 (mod 3)`, hence nonzero. -/
theorem six_value_mod3_four_two_nonzero
    {b1 b2 a1 a2 a3 a4 : ℤ}
    (hb1 : b1 % 3 = 1) (hb2 : b2 % 3 = 1)
    (ha1 : a1 % 3 = 0) (ha2 : a2 % 3 = 0) (ha3 : a3 % 3 = 0) (ha4 : a4 % 3 = 0) :
    dividedDiffNum24 b1 b2 a1 a2 a3 a4 % 3 = 2 ∧
    dividedDiffNum24 b1 b2 a1 a2 a3 a4 ≠ 0 := by
  set y1 := b1 / 3; set y2 := b2 / 3
  set x1 := a1 / 3; set x2 := a2 / 3; set x3 := a3 / 3; set x4 := a4 / 3
  have hb1' : b1 = 3 * y1 + 1 := by omega
  have hb2' : b2 = 3 * y2 + 1 := by omega
  have ha1' : a1 = 3 * x1 := by omega
  have ha2' : a2 = 3 * x2 := by omega
  have ha3' : a3 = 3 * x3 := by omega
  have ha4' : a4 = 3 * x4 := by omega
  have hmod3 : (dividedDiffNum24 b1 b2 a1 a2 a3 a4 : ZMod 3) = 2 := by
    rw [hb1', hb2', ha1', ha2', ha3', ha4']
    dsimp only [dividedDiffNum24]
    push_cast
    have h3 : (3 : ZMod 3) = 0 := by decide
    simp only [h3, zero_mul, zero_add, add_zero, mul_zero, mul_one, one_mul]
    decide
  have hrem : dividedDiffNum24 b1 b2 a1 a2 a3 a4 % 3 = 2 := by
    have h := (ZMod.intCast_eq_intCast_iff _ 2 3).mp (by simpa using hmod3)
    rw [Int.ModEq] at h
    omega
  exact ⟨hrem, by omega⟩

/-! ### Unique Height-6 Exceptional `{1, 3}` Alphabet `E₁`, `E₂`, and Quadratic Deviation -/

/-- Exact Lagrange weight `l_e = 1 / ∏_{f ≠ e} (e - f)` for a list of distinct integers. -/
def lagrangeWeight (E : List ℤ) (e : ℤ) : ℚ :=
  (1 : ℚ) / (((E.filter (fun f => f != e)).foldl (fun acc f => acc * (e - f)) 1 : ℤ) : ℚ)

/-- Pure-integer fraction representation `(num, den)` of `lagrangeWeight E e`. -/
def lagrangeFrac (E : List ℤ) (e : ℤ) : ℤ × ℤ :=
  (1, (E.filter (fun f => f != e)).foldl (fun acc f => acc * (e - f)) 1)

/-- Exact integer cross-multiplied fraction addition `(a/b) + (c/d) = (ad + bc)/(bd)`. -/
def addFrac (x y : ℤ × ℤ) : ℤ × ℤ :=
  (x.1 * y.2 + y.1 * x.2, x.2 * y.2)

/-- Profile key `r + 2c` for legal integers (`e % 3 < 2`). -/
def profileKey (e : ℤ) : ℤ :=
  e % 2 + 2 * (e % 3)

/-- **Theorem 18.1 (Quadratic self-contraction identity):**
On any split cell with parameter `θ` and deviation `h ∈ {-θ, 1 - θ}`,
`h² = (1 - 2θ) h + θ(1 - θ)`. -/
theorem deviation_quadratic_identity {R : Type*} [CommRing R] {θ h : R}
    (hh : h = -θ ∨ h = 1 - θ) :
    h ^ 2 = (1 - 2 * θ) * h + θ * (1 - θ) := by
  rcases hh with rfl | rfl <;> ring

/-- **Sections 16 & 17 (The unique height-6 exceptional `{1, 3}` alphabet `E₁`):**
For `E₁ = [-6, -5, -2, 0, 3, 4]` and `λ = [-1, 2, -3, 3, -2, 1]`:
1. The cell sums of the Lagrange weights satisfy `l₀₀ = l₁₁ = -l₁₀ = -l₀₁ ≠ 0`.
2. The cell weights `θ` are `(-1/2, 3/2)` on `00` and `(3/2, -1/2)` on `01`,
   whose doubled deviations `2(1 - θ)` and `2(-θ)` lie in `{1, 3}`.
3. The histogram vector `λ` annihilates powers `0, 1, 2, 3, 4` and gives `2160`
   at degree `5`. -/
theorem height_six_exceptional_E1 :
    let E1 : List ℤ := [-6, -5, -2, 0, 3, 4]
    let l00 := lagrangeWeight E1 (-6) + lagrangeWeight E1 0
    let l10 := lagrangeWeight E1 3
    let l01 := lagrangeWeight E1 (-2) + lagrangeWeight E1 4
    let l11 := lagrangeWeight E1 (-5)
    l00 = l11 ∧ l10 = -l11 ∧ l01 = -l11 ∧ l11 ≠ 0 ∧
    lagrangeWeight E1 (-6) / l00 = -1 / 2 ∧
    lagrangeWeight E1 0 / l00 = 3 / 2 ∧
    lagrangeWeight E1 (-2) / l01 = 3 / 2 ∧
    lagrangeWeight E1 4 / l01 = -1 / 2 ∧
    (∀ d ∈ ({0, 1, 2, 3, 4} : Finset ℕ),
      (-1 : ℤ) * (-6) ^ d + 2 * (-5) ^ d + (-3) * (-2) ^ d +
      3 * 0 ^ d + (-2) * 3 ^ d + 1 * 4 ^ d = 0) ∧
    ((-1 : ℤ) * (-6) ^ 5 + 2 * (-5) ^ 5 + (-3) * (-2) ^ 5 +
      3 * 0 ^ 5 + (-2) * 3 ^ 5 + 1 * 4 ^ 5 = 2160) := by
  dsimp only [lagrangeWeight]
  refine ⟨by norm_num, by norm_num, by norm_num, by norm_num, by norm_num,
          by norm_num, by norm_num, by norm_num, by decide, by norm_num⟩

/-- **Section 17 (The height-8 exceptional `{-1, 3}` alphabet `E₂`):**
For `E₂ = [-8, -6, -3, 1, 4, 6]`, the annihilator condition holds with
`θ = (3/4, 1/4)` on `00` and `(1/4, 3/4)` on `01` (scaled deviations `{-1, 3}`). -/
theorem height_eight_exceptional_E2 :
    let E2 : List ℤ := [-8, -6, -3, 1, 4, 6]
    let l00 := lagrangeWeight E2 (-6) + lagrangeWeight E2 6
    let l10 := lagrangeWeight E2 (-3)
    let l01 := lagrangeWeight E2 (-8) + lagrangeWeight E2 4
    let l11 := lagrangeWeight E2 1
    l00 = l11 ∧ l10 = -l11 ∧ l01 = -l11 ∧ l11 ≠ 0 ∧
    lagrangeWeight E2 (-6) / l00 = 3 / 4 ∧
    lagrangeWeight E2 6 / l00 = 1 / 4 ∧
    lagrangeWeight E2 (-8) / l01 = 1 / 4 ∧
    lagrangeWeight E2 4 / l01 = 3 / 4 := by
  dsimp only [lagrangeWeight]
  refine ⟨by norm_num, by norm_num, by norm_num, by norm_num, by norm_num,
          by norm_num, by norm_num, by norm_num⟩

/-- Helper predicate testing whether a 6-element list of distinct legal integers
satisfies the fourth-moment exceptional condition (18) via exact integer fractions. -/
def isExceptionalSix (E : List ℤ) : Bool :=
  let c0 := E.filter (fun e => profileKey e == 0)
  let c1 := E.filter (fun e => profileKey e == 1)
  let c2 := E.filter (fun e => profileKey e == 2)
  let c3 := E.filter (fun e => profileKey e == 3)
  if c0.isEmpty || c1.isEmpty || c2.isEmpty || c3.isEmpty then false
  else
    let s1 := (c1.map (lagrangeFrac E)).foldl addFrac (0, 1)
    let s2 := (c2.map (lagrangeFrac E)).foldl addFrac (0, 1)
    let s3 := (c3.map (lagrangeFrac E)).foldl addFrac (0, 1)
    let u13 := addFrac s1 s3
    let u23 := addFrac s2 s3
    (u13.1 == 0) && (u23.1 == 0)

/-- All strictly increasing 6-subsets of legal integers (`e % 3 < 2`) in `[-6, 6]`. -/
def legalHeight6Sets : List (List ℤ) :=
  let adm : List ℤ := [-6, -5, -3, -2, 0, 1, 3, 4, 6]
  adm.sublistsLen 6

/-- **Section 17 (Uniqueness of `E₁` at height `≤ 6`):**
Among all strictly increasing 6-element legal alphabets in `[-6, 6]`,
`[-6, -5, -2, 0, 3, 4]` is the *unique* exceptional alphabet (and in
particular no exceptional alphabet exists of height `≤ 5`). -/
theorem height_six_E1_unique :
    legalHeight6Sets.filter isExceptionalSix = [[-6, -5, -2, 0, 3, 4]] := by
  decide

end OneIntegerComplexity
