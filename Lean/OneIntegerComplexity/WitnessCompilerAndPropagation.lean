import Mathlib.Tactic

/-!
# Witness Compiler, Even-Digit Local Solution, and 2/17 Carry Propagation

This module formalizes the exact combinatorial and arithmetic cores of
Sections 11 and 21 of *One Integer for All the Tests* (Theorems 11.1, 21.2,
and 21.3 in the digested manuscript; originally Theorems 12.1, 23.2, and 23.3):
- Binary carry-parity equivalence (`binary_carry_parity_iff_eq`) and ternary
  carry-parity equivalence (`ternary_carry_parity_iff_mod2`).
- Exact uniqueness of the modulo-3 AND gadget on binary digits
  (`and_gadget_unique_binary`).
- Validity of the local even-digit (`{0, 2}`) solution with private carries
  (`even_local_solution_valid`).
- Sparse `4h` edit identities for Proposition 21.1 (`sparse_pin_edit_valid`).
- Exact classification of modulo-3 complement rows over `{0, 1, 2}`
  (`complement_row_ternary_classification`), low-bit forcing
  (`complement_row_low_bits_zero_forces_twos`), directed-cycle all-or-nothing
  propagation (`cycle_propagation_all_or_nothing`), and the sharp `2/17`
  positive quota bound with zero new positions
  (`propagated_system_two_seventeenth_quota`).
- The prescribed-fraction quota bound for any `0 < δ < 1`
  (`prescribed_fraction_quota_forces_mode_zero`).
-/

namespace OneIntegerComplexity

/-- **Theorem 11.1 (Binary carry-parity identity):**
On binary digits `z₁, z₂ ∈ {0, 1}`, the integer carry equation
`z₁ + 2c = z₂ + 2d` with private bits `c, d ∈ {0, 1}` holds if and only if
`z₁ = z₂`. -/
theorem binary_carry_parity_iff_eq {z1 z2 : ℕ} (h1 : z1 ≤ 1) (h2 : z2 ≤ 1) :
    (∃ c d : ℕ, c ≤ 1 ∧ d ≤ 1 ∧ z1 + 2 * c = z2 + 2 * d) ↔ z1 = z2 := by
  constructor
  · rintro ⟨c, d, _, _, heq⟩
    omega
  · intro heq
    exact ⟨0, 0, by omega, by omega, by omega⟩

/-- **Theorem 11.1 (Ternary carry-parity identity):**
On digits `z₁, z₂ ∈ {0, 1, 2}`, the integer carry equation `z₁ + 2c = z₂ + 2d`
with private bits `c, d ∈ {0, 1}` holds if and only if `z₁` and `z₂` have the
same parity. -/
theorem ternary_carry_parity_iff_mod2 {z1 z2 : ℕ} (h1 : z1 ≤ 2) (h2 : z2 ≤ 2) :
    (∃ c d : ℕ, c ≤ 1 ∧ d ≤ 1 ∧ z1 + 2 * c = z2 + 2 * d) ↔ z1 % 2 = z2 % 2 := by
  constructor
  · rintro ⟨c, d, _, _, heq⟩
    omega
  · intro hmod
    refine ⟨z2 / 2, z1 / 2, by omega, by omega, ?_⟩
    omega

/-- **Theorem 11.1 (Unique binary extension of the modulo-3 AND gadget):**
For binary `a, b, w', u, v, t ∈ {0, 1}`, the three modulo-3 rows
`u + w' + (1 - a) ≡ 1`, `v + w' + (1 - b) ≡ 1`, `u + v + t ≡ 1 (mod 3)`
hold if and only if `w' = a * b` and `(u, v, t)` take their unique forced
binary values. -/
theorem and_gadget_unique_binary {a b w u v t : ℕ}
    (ha : a ≤ 1) (hb : b ≤ 1) (hw : w ≤ 1) (hu : u ≤ 1) (hv : v ≤ 1) (ht : t ≤ 1) :
    ((u + w + (1 - a)) % 3 = 1 ∧
     (v + w + (1 - b)) % 3 = 1 ∧
     (u + v + t) % 3 = 1) ↔
    (w = a * b ∧ u = a - a * b ∧ v = b - a * b ∧ t = 1 + 2 * (a * b) - a - b) := by
  interval_cases a <;> interval_cases b <;> interval_cases w <;>
    interval_cases u <;> interval_cases v <;> interval_cases t <;> decide

/-- **Theorem 11.1(2)--(3) (Local even-digit solution):**
Placing `(2, 2)` on the first two positions of every row with right-hand side
`b = 1` (length `2` or `3`) and `0` elsewhere gives exact row sums `b + 3b`
and satisfies every path identity with private carries `c, d ∈ {0, 1}`. -/
theorem even_local_solution_valid :
    (2 + 2 = 1 + 3 * 1) ∧
    (2 + 2 + 0 = 1 + 3 * 1) ∧
    (0 + 0 = 0 + 3 * 0) ∧
    (∀ z1 z2 : ℕ, (z1 = 0 ∨ z1 = 2) → (z2 = 0 ∨ z2 = 2) →
      ∃ c d : ℕ, c ≤ 1 ∧ d ≤ 1 ∧ z1 + 2 * c = z2 + 2 * d) := by
  refine ⟨rfl, rfl, rfl, ?_⟩
  intro z1 z2 h1 h2
  exact (ternary_carry_parity_iff_mod2 (by omega) (by omega)).mpr (by omega)

/-- **Proposition 21.1 (Sparse pin-edit identities):**
Flipping a mismatched pin `(v, o)` from `(0, 0)` to `(2, 2)` (when `b = 1`)
or from `(1, 0)` to `(1, 2)` (when `b = 0`) preserves both parities and
achieves the target sum modulo 3. -/
theorem sparse_pin_edit_valid :
    (2 % 2 = 0 % 2 ∧ 2 % 2 = 0 % 2 ∧ (2 + 2) % 3 = 1) ∧
    (1 % 2 = 1 % 2 ∧ 2 % 2 = 0 % 2 ∧ (1 + 2) % 3 = 0) := by
  decide

/-- **Theorem 21.3 (Complement row classification over `{0, 1, 2}`):**
For `x, y ∈ {0, 1, 2}`, `(x + y) % 3 = 1` holds if and only if
`(x, y) ∈ {(0, 1), (1, 0), (2, 2)}`. -/
theorem complement_row_ternary_classification {x y : ℕ} (hx : x ≤ 2) (hy : y ≤ 2) :
    (x + y) % 3 = 1 ↔ (x = 0 ∧ y = 1) ∨ (x = 1 ∧ y = 0) ∨ (x = 2 ∧ y = 2) := by
  interval_cases x <;> interval_cases y <;> decide

/-- Bit-decomposition encoding `z = e + 2f` with `e, f ∈ {0, 1}` and `e + f ≤ 1`. -/
structure TernaryBits (z : ℕ) where
  e : ℕ
  f : ℕ
  he : e ≤ 1
  hf : f ≤ 1
  hsum : e + f ≤ 1
  hval : z = e + 2 * f

/-- In the unique bit encoding `z = e + 2f` (`e + f ≤ 1`), `f = 1 ↔ z = 2`. -/
theorem TernaryBits.f_eq_one_iff {z : ℕ} (b : TernaryBits z) : b.f = 1 ↔ z = 2 := by
  have := b.he; have := b.hf; have := b.hsum; have := b.hval
  omega

/-- **Theorem 21.3 (Low-bit zeroing forces `(2, 2)` on a complement row):**
On any complement row `z₁ + z₂ ≡ 1 (mod 3)`, if both low bits vanish
(`e₁ = e₂ = 0`), then both digits equal `2` (`f₁ = f₂ = 1`). -/
theorem complement_row_low_bits_zero_forces_twos {z1 z2 : ℕ}
    (b1 : TernaryBits z1) (b2 : TernaryBits z2)
    (hrow : (z1 + z2) % 3 = 1) (he1 : b1.e = 0) (he2 : b2.e = 0) :
    z1 = 2 ∧ z2 = 2 ∧ b1.f = 1 ∧ b2.f = 1 := by
  have := b1.he; have := b1.hf; have := b1.hsum; have := b1.hval
  have := b2.he; have := b2.hf; have := b2.hsum; have := b2.hval
  omega

/-- **Theorem 21.3 (Directed-cycle propagation across `B` complement rows):**
Given `B ≥ 1` complement rows arranged in a cycle where any `2` in row `r`
forces both low bits of row `r + 1 (mod B)` to vanish (via `f_i + e_j ≤ 1`),
if *any* row contains a `2`, then *every* position in *every* complement row
equals `2` (forcing at least `2B` twos). -/
theorem cycle_propagation_all_or_nothing {B : ℕ} (hB : 0 < B)
    (z1 z2 : Fin B → ℕ)
    (b1 : ∀ r, TernaryBits (z1 r))
    (b2 : ∀ r, TernaryBits (z2 r))
    (hrow : ∀ r, (z1 r + z2 r) % 3 = 1)
    (hprop : ∀ r : Fin B,
      let nxt : Fin B := ⟨(r.val + 1) % B, Nat.mod_lt _ hB⟩
      (b1 r).f + (b1 nxt).e ≤ 1 ∧ (b1 r).f + (b2 nxt).e ≤ 1 ∧
      (b2 r).f + (b1 nxt).e ≤ 1 ∧ (b2 r).f + (b2 nxt).e ≤ 1)
    (hex : ∃ r0 : Fin B, z1 r0 = 2 ∨ z2 r0 = 2) :
    ∀ r : Fin B, z1 r = 2 ∧ z2 r = 2 := by
  obtain ⟨r0, hr0⟩ := hex
  have hstep : ∀ r : Fin B, (z1 r = 2 ∨ z2 r = 2) →
      let nxt : Fin B := ⟨(r.val + 1) % B, Nat.mod_lt _ hB⟩
      z1 nxt = 2 ∧ z2 nxt = 2 := by
    intro r hr
    let nxt : Fin B := ⟨(r.val + 1) % B, Nat.mod_lt _ hB⟩
    have hp := hprop r
    dsimp only at hp
    have hlow : (b1 nxt).e = 0 ∧ (b2 nxt).e = 0 := by
      rcases hr with h1 | h2
      · have hf1 : (b1 r).f = 1 := (b1 r).f_eq_one_iff.mpr h1
        exact ⟨by dsimp only [nxt]; omega, by dsimp only [nxt]; omega⟩
      · have hf2 : (b2 r).f = 1 := (b2 r).f_eq_one_iff.mpr h2
        exact ⟨by dsimp only [nxt]; omega, by dsimp only [nxt]; omega⟩
    have hboth := complement_row_low_bits_zero_forces_twos (b1 nxt) (b2 nxt) (hrow nxt) hlow.1 hlow.2
    exact ⟨hboth.1, hboth.2.1⟩
  have hwalk : ∀ k : ℕ, 1 ≤ k →
      let idx : Fin B := ⟨(r0.val + k) % B, Nat.mod_lt _ hB⟩
      z1 idx = 2 ∧ z2 idx = 2 := by
    intro k hk
    induction k with
    | zero => omega
    | succ k ih =>
      by_cases hk0 : k = 0
      · subst hk0
        exact hstep r0 hr0
      · have hprev := ih (by omega)
        have hnxt := hstep ⟨(r0.val + k) % B, Nat.mod_lt _ hB⟩ (Or.inl hprev.1)
        have hmod : ((r0.val + k) % B + 1) % B = (r0.val + (k + 1)) % B := by
          rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod, Nat.add_assoc]
        simpa [Fin.mk.injEq, hmod] using hnxt
  intro r
  let k : ℕ := B + r.val - r0.val
  have hk1 : 1 ≤ k := by
    have := r0.isLt
    omega
  have hkmod : (r0.val + k) % B = r.val := by
    have h1 : r0.val + k = r.val + B := by
      have := r0.isLt
      omega
    rw [h1, Nat.add_mod_right, Nat.mod_eq_of_lt r.isLt]
  have hres := hwalk k hk1
  have hfin : (⟨(r0.val + k) % B, Nat.mod_lt _ hB⟩ : Fin B) = r := by
    ext
    exact hkmod
  rwa [hfin] at hres

/-- **Theorem 21.3 (Exact `2/17` robust Boolean quota with zero new positions):**
In the compiler of Theorem 11.1 with `B ≥ 1` complement rows, `g_and ≤ B` AND
gadgets (9 positions each), `g_pin ≤ B` source pins (3 positions each), and
3 acceptance-pin positions, the total length `L = 2B + 9 g_and + 3 g_pin + 3`
satisfies `L ≤ 17 B`. Hence if any shared position takes digit `2` (forcing
its assigned complement row and thus all `2B` complement positions to equal
`2`), then at least `(2/17) * L` shared positions equal `2`. -/
theorem propagated_system_two_seventeenth_quota
    {B g_and g_pin twos : ℕ}
    (hB : 1 ≤ B) (hand : g_and ≤ B) (hpin : g_pin ≤ B)
    (htwos : 2 * B ≤ twos) :
    let L := 2 * B + 9 * g_and + 3 * g_pin + 3
    L ≤ 17 * B ∧ 2 * L ≤ 17 * twos := by
  intro L
  have hL : L ≤ 17 * B := by dsimp [L]; omega
  exact ⟨hL, by omega⟩

/-- **Theorem 21.2 (Prescribed positive fraction `0 < δ < 1`):**
Choosing `B` strictly above `δ * L / (1 - δ)` ensures `B > δ * (L + B)`,
so any solution with at most `δ * (L + B)` occurrences of `2` cannot set
the mode bit `g = 1` (which puts `2` on all `B` auxiliary positions). -/
theorem prescribed_fraction_quota_forces_mode_zero {δ L B : ℝ}
    (hδ1 : δ < 1) (hB : δ * L / (1 - δ) < B) :
    δ * (L + B) < B := by
  have hpos : 0 < 1 - δ := sub_pos.mpr hδ1
  have h1 : δ * L < B * (1 - δ) := (div_lt_iff₀ hpos).mp hB
  linarith

end OneIntegerComplexity
