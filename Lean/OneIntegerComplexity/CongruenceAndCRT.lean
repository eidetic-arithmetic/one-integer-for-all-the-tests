import Mathlib.Tactic
import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Nat.Prime.Basic

/-!
# Congruence, CRT Compatibility, Answer-Only Lifts, and Algebraic Identities

This module formalizes the unconditional algebraic and congruence cores of
Sections 2--5 and 9--10 of *One Integer for All the Tests*:
- Two-bit cube expansion and mixed-difference recovery (`mixedDiff`).
- Theorem 2.1 (`four_value_second_moment_nonzero`): for *every* answer-only
  integral lift of two Boolean tests modulo 2 and 3, either the first or the
  second weighted moment has nonzero mixed difference.
- Equation (4) (`signed_lift_square_identity`): the signed lift `3R - 2C`.
- Theorem 2.2 (`no_integer_simultaneous_2_3_idempotent` and
  `crt_idempotent_exists_coprime`): coherent finite-quotient idempotents
  exist at every modulus `m`, yet no single integer induces them on a mixed
  profile.
- Equation (6) (`idempotent_pretender_height_bound`): `D ∣ u(u - 1) → D ≤ |u|(|u| + 1)`.
- Section 8 (`booleanity_gate_propagation`) and Theorem 10.1
  (`ips_quadratic_and_linear_identities`): exact algebraic identities for
  local Booleanity certificates and the quadratic/linear IPS escapes.
-/

namespace OneIntegerComplexity

/-- The mixed difference `d - b - c + a` of a four-entry table `(a, b, c, d)`
indexed by profiles `(0,0), (1,0), (0,1), (1,1)`. -/
def mixedDiff {R : Type*} [AddCommGroup R] (a b c d : R) : R :=
  d - b - c + a

/-- A four-entry integer table satisfies the mod-2 and mod-3 CRT conditions
(Equation (1)) when its residues match `(0,0), (1,0), (0,1), (1,1)`. -/
def IsLegalFourTable (a b c d : ℤ) : Prop :=
  a % 2 = 0 ∧ a % 3 = 0 ∧
  b % 2 = 1 ∧ b % 3 = 0 ∧
  c % 2 = 0 ∧ c % 3 = 1 ∧
  d % 2 = 1 ∧ d % 3 = 1

/-- Expansion of any function `h : {0,1}² → R` on the two-bit cube in terms
of `1, r, c, r*c` with coefficient `mixedDiff` on `r*c` (Equation (3)). -/
theorem two_bit_cube_expansion {R : Type*} [CommRing R]
    (a b c d : R) (r s : Bool) :
    let r' : R := if r then 1 else 0
    let s' : R := if s then 1 else 0
    a + (b - a) * r' + (c - a) * s' + mixedDiff a b c d * (r' * s') =
      if r then (if s then d else b) else (if s then c else a) := by
  unfold mixedDiff
  cases r <;> cases s <;> simp <;> ring

/-- If the first-moment mixed difference of a four-entry table vanishes, then
its second-moment mixed difference equals `2 * (b - a) * (c - a)`. -/
theorem mixedDiff_sq_of_mixedDiff_eq_zero {R : Type*} [CommRing R]
    {a b c d : R} (h0 : mixedDiff a b c d = 0) :
    mixedDiff (a ^ 2) (b ^ 2) (c ^ 2) (d ^ 2) = 2 * (b - a) * (c - a) := by
  unfold mixedDiff at h0 ⊢
  have hd : d = b + c - a := by linear_combination h0
  rw [hd]
  ring

/-- **Theorem 2.1 (Two uses, every choice of representatives):**
For every legal answer-only integral lift `(a, b, c, d)` of `(R, C)` modulo
2 and 3, either the first moment or the second moment has nonzero mixed
difference (recovering `J = W(RC)` over `ℚ`). -/
theorem four_value_second_moment_nonzero {a b c d : ℤ}
    (h : IsLegalFourTable a b c d) :
    mixedDiff a b c d ≠ 0 ∨ mixedDiff (a ^ 2) (b ^ 2) (c ^ 2) (d ^ 2) ≠ 0 := by
  by_cases h0 : mixedDiff a b c d = 0
  · right
    rw [mixedDiff_sq_of_mixedDiff_eq_zero h0]
    rcases h with ⟨ha2, ha3, hb2, _, _, hc3, _, _⟩
    have hba : b - a ≠ 0 := by omega
    have hca : c - a ≠ 0 := by omega
    exact mul_ne_zero (mul_ne_zero (by norm_num) hba) hca
  · left
    exact h0

/-- **Equation (4) (Signed CRT lift `3R - 2C`):**
For binary `r, c ∈ {0, 1}`, the signed lift `a = 3r - 2c` satisfies the
mod-2 and mod-3 CRT conditions, has vanishing first mixed difference, and
obeys `a² = 9r + 4c - 12rc`. -/
theorem signed_lift_square_identity (r c : ℤ)
    (hr : r = 0 ∨ r = 1) (hc : c = 0 ∨ c = 1) :
    (3 * r - 2 * c) % 2 = r ∧
    (3 * r - 2 * c) % 3 = c ∧
    (3 * r - 2 * c) ^ 2 = 9 * r + 4 * c - 12 * (r * c) := by
  rcases hr with rfl | rfl <;> rcases hc with rfl | rfl <;> norm_num

/-- **Theorem 2.2(1) (Coherent finite-quotient idempotents):**
For any positive modulus `m = 2^e * m'` with `m'` odd, there exists an
idempotent `e_m ∈ ℤ/mℤ` mapping to `1` modulo `2^e` and `0` modulo `m'`.
For any bits `r, c ∈ {0, 1}`, every positive power of `e_m * r + (1 - e_m) * c`
equals itself. -/
theorem crt_idempotent_exists_coprime (e m' : ℕ) (hm' : Odd m') :
    ∃ em : ZMod (2 ^ e * m'),
      em ^ 2 = em ∧
      ZMod.castHom (dvd_mul_right (2 ^ e) m') (ZMod (2 ^ e)) em = 1 ∧
      ZMod.castHom (dvd_mul_left m' (2 ^ e)) (ZMod m') em = 0 ∧
      ∀ (r c : ZMod (2 ^ e * m')) (d : ℕ),
        (r = 0 ∨ r = 1) → (c = 0 ∨ c = 1) → 1 ≤ d →
        (em * r + (1 - em) * c) ^ d = em * r + (1 - em) * c := by
  have hcop : Nat.Coprime (2 ^ e) m' :=
    (Nat.Coprime.symm (Nat.coprime_two_right.mpr hm')).pow_left e
  let φ := ZMod.chineseRemainder hcop
  let em : ZMod (2 ^ e * m') := φ.symm (1, 0)
  have hem_map : φ em = (1, 0) := φ.apply_symm_apply (1, 0)
  have h1 : ZMod.castHom (dvd_mul_right (2 ^ e) m') (ZMod (2 ^ e)) em = 1 := by
    have hf := congrArg Prod.fst hem_map
    simpa [φ, ZMod.chineseRemainder] using hf
  have h2 : ZMod.castHom (dvd_mul_left m' (2 ^ e)) (ZMod m') em = 0 := by
    have hs := congrArg Prod.snd hem_map
    simpa [φ, ZMod.chineseRemainder] using hs
  have hem_sq : em ^ 2 = em := by
    apply φ.injective
    rw [map_pow, hem_map]
    ext <;> simp
  refine ⟨em, hem_sq, h1, h2, ?_⟩
  intro r c d hr hc hd
  have hidem : (em * r + (1 - em) * c) ^ 2 = em * r + (1 - em) * c := by
    have hmul : em * (1 - em) = 0 := by
      calc em * (1 - em) = em - em ^ 2 := by ring
        _ = em - em := by rw [hem_sq]
        _ = 0 := sub_self em
    have hr2 : r ^ 2 = r := by rcases hr with rfl | rfl <;> simp
    have hc2 : c ^ 2 = c := by rcases hc with rfl | rfl <;> simp
    have h1em2 : (1 - em) ^ 2 = 1 - em := by
      calc (1 - em) ^ 2 = 1 - 2 * em + em ^ 2 := by ring
        _ = 1 - 2 * em + em := by rw [hem_sq]
        _ = 1 - em := by ring
    calc (em * r + (1 - em) * c) ^ 2
        = em ^ 2 * r ^ 2 + 2 * (em * (1 - em)) * (r * c) + (1 - em) ^ 2 * c ^ 2 := by ring
      _ = em * r + 2 * 0 * (r * c) + (1 - em) * c := by rw [hem_sq, hr2, hmul, h1em2, hc2]
      _ = em * r + (1 - em) * c := by ring
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le' hd
  induction k with
  | zero => simp
  | succ k ih =>
    rw [show k + 1 + 1 = (k + 1) + 1 from rfl, pow_succ, ih (by omega), ← pow_two, hidem]

/-- **Theorem 2.2(2) (No integer induces the coherent profinite family):**
If an integer `a` agrees with `r` modulo every power of `2` and with `c`
modulo every power of `3`, then `r = c`. -/
theorem no_integer_simultaneous_2_3_idempotent {a r c : ℤ}
    (h2 : ∀ e : ℕ, (2 : ℤ) ^ e ∣ (a - r))
    (h3 : ∀ f : ℕ, (3 : ℤ) ^ f ∣ (a - c)) :
    r = c := by
  have har : a - r = 0 := by
    by_contra hne
    have hpos : 0 < (a - r).natAbs := Int.natAbs_pos.mpr hne
    have hdvd : 2 ^ (a - r).natAbs ∣ (a - r).natAbs := by
      have h := h2 (a - r).natAbs
      rw [← Int.natAbs_dvd_natAbs] at h
      simpa [Int.natAbs_pow] using h
    have hle : 2 ^ (a - r).natAbs ≤ (a - r).natAbs := Nat.le_of_dvd hpos hdvd
    exact absurd hle (not_le.mpr (Nat.lt_two_pow_self))
  have hac : a - c = 0 := by
    by_contra hne
    have hpos : 0 < (a - c).natAbs := Int.natAbs_pos.mpr hne
    have hdvd : 3 ^ (a - c).natAbs ∣ (a - c).natAbs := by
      have h := h3 (a - c).natAbs
      rw [← Int.natAbs_dvd_natAbs] at h
      simpa [Int.natAbs_pow] using h
    have hle : 3 ^ (a - c).natAbs ≤ (a - c).natAbs := Nat.le_of_dvd hpos hdvd
    have hlt : (a - c).natAbs < 3 ^ (a - c).natAbs :=
      lt_of_lt_of_le Nat.lt_two_pow_self (Nat.pow_le_pow_left (by norm_num) _)
    exact absurd hle (not_le.mpr hlt)
  omega

/-- **Equation (6) (Height price for pretending to be idempotent):**
If `u ∉ {0, 1}` and `D ∣ u * (u - 1)`, then `D ≤ |u| * (|u| + 1)`. -/
theorem idempotent_pretender_height_bound {u D : ℤ}
    (hu0 : u ≠ 0) (hu1 : u ≠ 1) (hD : D ∣ u * (u - 1)) :
    D ≤ |u| * (|u| + 1) := by
  have hne : u * (u - 1) ≠ 0 := mul_ne_zero hu0 (sub_ne_zero.mpr hu1)
  have hle1 : D ≤ |u * (u - 1)| := by
    rcases hD with ⟨q, hq⟩
    have hqne : q ≠ 0 := by
      intro h0
      rw [h0, mul_zero] at hq
      exact hne hq
    have hq1 : 1 ≤ |q| := Int.one_le_abs hqne
    calc D ≤ |D| := le_abs_self D
      _ = |D| * 1 := (mul_one _).symm
      _ ≤ |D| * |q| := mul_le_mul_of_nonneg_left hq1 (abs_nonneg D)
      _ = |D * q| := (abs_mul D q).symm
      _ = |u * (u - 1)| := by rw [hq]
  have hle2 : |u * (u - 1)| ≤ |u| * (|u| + 1) := by
    rw [abs_mul]
    have htri : |u - 1| ≤ |u| + 1 := by
      calc |u - 1| = |u + (-1)| := by ring_nf
        _ ≤ |u| + |-1| := abs_add_le u (-1)
        _ = |u| + 1 := by norm_num
    exact mul_le_mul_of_nonneg_left htri (abs_nonneg u)
  exact le_trans hle1 hle2

/-- **Section 8 (Local Booleanity certificate identities):**
Both AND and NOT propagate local Booleanity defects `x² - x` linearly. -/
theorem booleanity_gate_propagation {R : Type*} [CommRing R] (x y : R) :
    (x * y) ^ 2 - x * y = y ^ 2 * (x ^ 2 - x) + x * (y ^ 2 - y) ∧
    (1 - x) ^ 2 - (1 - x) = x ^ 2 - x := by
  constructor <;> ring

/-- **Theorem 10.1 / Equation (9) (IPS quadratic and linear escapes):**
Both `D_quad` and `D_lin` evaluate identically to `1` upon substituting
`Y = 1 - t*P` and `Z = t³` in any commutative ring. -/
theorem ips_quadratic_and_linear_identities {R : Type*} [CommRing R] (t P : R) :
    (1 - t * P) * (1 + 2 * t * P) - (1 - t * P) ^ 2 * (t * P) + t ^ 3 * P ^ 3 = 1 ∧
    (1 - t * P) * (1 + t * P + t ^ 2 * P ^ 2) + t ^ 3 * P ^ 3 = 1 := by
  constructor <;> ring

end OneIntegerComplexity
