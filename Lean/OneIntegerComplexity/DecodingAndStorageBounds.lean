import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Nat.Choose.Sum

/-!
# Decoding Rank Defects, Weighted Averaging, Address Storage, and Width Thresholds

This module formalizes the quantitative combinatorial, linear-algebraic, and
analytic cores of Sections 7, 13, 14, 18, 19, and 20 of *One Integer for All
the Tests*:
- Lemma 7.1 (`expander_balanced_cut_split`): incompatible vertex and edge
  partitions force a linear number of split blocks across every balanced cut.
- Theorem 13.3 (`two_digit_pigeonhole_dimension` and
  `two_digit_walsh_parameters`): two-digit pigeonhole fiber counting and the
  rank defect bound `(m - l) + (h - d) ≤ 3r + 2b` (and `3r + 2b ≤ βh` at
  modulus 9).
- Theorem 14.1 & Corollary 14.2 (`minimum_width_storage_threshold`): for `k`
  independent blocks and storage surplus `r ≤ k - 1`, any subset `S` with
  `h + |S| ≤ h + r` omits at least one block `i ∉ S`.
- Theorem 18.3 (`hadamard_square_rank_lower_bound`): entrywise squaring rank
  bound `m - 1 ≤ r + r(r + 1)/2 → 2(m - 1) ≤ r(r + 3)`.
- Theorem 19.1 (`one_digit_weighted_averaging`): exact weighted averaging
  contradiction producing a good name `v` with
  `h - l(v) + (1 - log_p d) k(v) ≤ r + b` and hence
  `h - l(v) + k(v) ≤ (r + b) / (1 - log_p d)`.
- Theorem 20.1 (`binomial_sum_chernoff_bound` and
  `address_storage_lower_bound`): the exact Chernoff/binomial volume bound
  `∑_{j ≤ k} C(b, j) ≤ (e * b / k)^k` and resulting storage bound
  `b ≥ (qD / e) * M^(1/D)`.
-/

namespace OneIntegerComplexity

/-- **Lemma 7.1 (Two incompatible partitions on an expander):**
If a `d`-regular graph on `n` vertices (`m = d * n` ports) has a balanced cut
with at least `m / 3` ports on each side, `s` split vertex blocks, and every
set of whole vertices of size at least `n / 4` has at least `γ * n` incident
crossing edges (of which at most `d * s` touch split vertices), then either
`s ≥ min (n / 12) (γ * n / (2 * d))` or the number of split edge blocks is at
least `γ * n / 2`. -/
theorem expander_balanced_cut_split {n d s e_split : ℝ} {γ : ℝ}
    (hd : 0 < d) (hγ : 0 < γ)
    (hcross : s < n / 12 → γ * n - d * s ≤ e_split) :
    min (n / 12) (γ * n / (2 * d)) ≤ s ∨ γ * n / 2 ≤ e_split := by
  by_cases hs : s < min (n / 12) (γ * n / (2 * d))
  · right
    have hs1 : s < n / 12 := lt_of_lt_of_le hs (min_le_left _ _)
    have hs2 : s < γ * n / (2 * d) := lt_of_lt_of_le hs (min_le_right _ _)
    have hds : d * s < γ * n / 2 := by
      have h1 : s * (2 * d) < γ * n := (lt_div_iff₀ (by linarith)).mp hs2
      linarith
    have hc := hcross hs1
    linarith
  · left
    exact not_lt.mp hs

/-- **Theorem 13.3 (Two-digit rank defect bound modulo `p²`):**
With `m = h + r` record entries, a fiber dimension `d ≥ h - r - b`, and
Jacobian rank `l ≥ d`, the total rank defect `(m - l) + (h - d)` from kernel
and missing directions is at most `3r + 2b`. -/
theorem two_digit_rank_defect_bound {h r b d l : ℕ}
    (hd : h ≤ d + r + b) (hl : d ≤ l) :
    (h + r - l) + (h - d) ≤ 3 * r + 2 * b := by
  omega

/-- **Theorem 13.3 (Pigeonhole fiber lower bound over `ℤ/p²ℤ`):**
If `H` has size at least `p^(2h - b)` and is partitioned into at most
`p^(h + r)` first-digit classes modulo `p`, then some class has size at least
`p^(h - r - b)`. -/
theorem two_digit_pigeonhole_fiber {α : Type*} {p h r b : ℕ}
    (hp : 1 ≤ p)
    (S : Finset α) (fiber : α → ℕ)
    (hS : S.card ≤ p ^ (h + r))
    (hsum : p ^ (2 * h - b) ≤ ∑ c ∈ S, fiber c)
    (hrb : r + b ≤ h) :
    ∃ c ∈ S, p ^ (h - r - b) ≤ fiber c := by
  by_contra hall
  push_neg at hall
  have hlt : ∑ c ∈ S, fiber c < S.card * p ^ (h - r - b) := by
    by_cases hne : S.Nonempty
    · calc ∑ c ∈ S, fiber c
          < ∑ _c ∈ S, p ^ (h - r - b) := Finset.sum_lt_sum_of_nonempty hne hall
        _ = S.card * p ^ (h - r - b) := by simp
    · rw [Finset.not_nonempty_iff_eq_empty.mp hne] at hsum
      simp only [Finset.sum_empty] at hsum
      have hpos : 1 ≤ p ^ (2 * h - b) := one_le_pow₀ hp
      omega
  have hpow : p ^ (h + r) * p ^ (h - r - b) = p ^ (2 * h - b) := by
    rw [← pow_add]
    congr 1
    omega
  have hbound : S.card * p ^ (h - r - b) ≤ p ^ (2 * h - b) := by
    rw [← hpow]
    exact Nat.mul_le_mul_right _ hS
  omega

/-- **Corollary 13.4 (Modulus-9 Walsh parameter check):**
With surplus `r ≤ β * h / 6` and failure exponent `b ≤ β * h / 4`, the
two-digit rank defect `3r + 2b` is at most `β * h`. -/
theorem two_digit_walsh_parameters {r b β h : ℝ}
    (hr : r ≤ β * h / 6) (hb : b ≤ β * h / 4) :
    3 * r + 2 * b ≤ β * h := by
  linarith

/-- **Theorem 14.1 & Corollary 14.2 (Missing block at width `h + k - 1`):**
If a constructible set `D_S` for `S ⊆ Fin k` satisfies the dimension bound
`h + S.card ≤ h + r` with `r < k`, then there exists an index `i : Fin k`
outside `S` (whose block `f_i` must be extracted). -/
theorem minimum_width_storage_threshold {k h r : ℕ}
    (S : Finset (Fin k)) (hdim : h + S.card ≤ h + r) (hr : r < k) :
    ∃ i : Fin k, i ∉ S := by
  have hcard : S.card < (Finset.univ : Finset (Fin k)).card := by
    rw [Finset.card_univ, Fintype.card_fin]
    omega
  obtain ⟨i, _, hi⟩ := Finset.exists_mem_notMem_of_card_lt_card hcard
  exact ⟨i, hi⟩

/-- **Theorem 18.3 (Hadamard-square rank bound):**
For an `m × m` matrix `H` of rank `r` whose entrywise square recovers
`J_m - I_m` (rank at least `m - 1`), `m - 1 ≤ r + r(r + 1)/2` implies
`2 * (m - 1) ≤ r * (r + 3)`. -/
theorem hadamard_square_rank_lower_bound {m r : ℕ}
    (hr : m - 1 ≤ r + r * (r + 1) / 2) :
    2 * (m - 1) ≤ r * (r + 3) := by
  have h1 : 2 * (r * (r + 1) / 2) ≤ r * (r + 1) := Nat.mul_div_le (r * (r + 1)) 2
  have h2 : 2 * (m - 1) ≤ 2 * r + 2 * (r * (r + 1) / 2) := by omega
  nlinarith

/-- **Theorem 19.1 (Weighted averaging step for one-digit transfer):**
Suppose `p > d ≥ 1` (real, `d < p`), and over a finite set `S` of good names:
1. `p^(2h - b) ≤ ∑_{v ∈ S} p^(l v)`, and
2. `∑_{v ∈ S} (p / d)^(k v) ≤ p^(h + r)`.
Then there exists `v ∈ S` satisfying
`h - l v + (1 - log d / log p) * k v ≤ r + b`, and consequently
`h - l v + k v ≤ (r + b) / (1 - log d / log p)`. -/
theorem one_digit_weighted_averaging {α : Type*} (S : Finset α)
    {p d h r b : ℝ} (hd : 1 ≤ d) (hdp : d < p)
    (l k : α → ℝ) (hl : ∀ v ∈ S, l v ≤ h)
    (hsum1 : p ^ (2 * h - b) ≤ ∑ v ∈ S, p ^ (l v))
    (hsum2 : ∑ v ∈ S, (p / d) ^ (k v) ≤ p ^ (h + r)) :
    ∃ v ∈ S,
      h - l v + (1 - Real.log d / Real.log p) * k v ≤ r + b ∧
      h - l v + k v ≤ (r + b) / (1 - Real.log d / Real.log p) := by
  have hp1 : 1 < p := lt_of_le_of_lt hd hdp
  have hp0 : 0 < p := by linarith
  have hd0 : 0 < d := by linarith
  have hlogp : 0 < Real.log p := Real.log_pos hp1
  have hlogd_nonneg : 0 ≤ Real.log d := Real.log_nonneg hd
  have hlogd_lt : Real.log d < Real.log p := Real.log_lt_log hd0 hdp
  have halpha_pos : 0 < 1 - Real.log d / Real.log p := by
    have : Real.log d / Real.log p < 1 := (div_lt_one hlogp).mpr hlogd_lt
    linarith
  have halpha_le : 1 - Real.log d / Real.log p ≤ 1 := by
    have : 0 ≤ Real.log d / Real.log p := div_nonneg hlogd_nonneg hlogp.le
    linarith
  have hex : ∃ v ∈ S, h - l v + (1 - Real.log d / Real.log p) * k v ≤ r + b := by
    by_contra hall
    push_neg at hall
    have hpt : ∀ v ∈ S, p ^ (l v) < p ^ (h - r - b) * (p / d) ^ (k v) := by
      intro v hv
      have hgt := hall v hv
      have hpd_eq : (p / d) ^ (k v) = p ^ ((1 - Real.log d / Real.log p) * k v) := by
        rw [Real.rpow_def_of_pos (div_pos hp0 hd0), Real.rpow_def_of_pos hp0]
        congr 1
        rw [Real.log_div hp0.ne' hd0.ne']
        field_simp [hlogp.ne']
      rw [hpd_eq, ← Real.rpow_add hp0]
      apply Real.rpow_lt_rpow_of_exponent_lt hp1
      linarith
    have hS_ne : S.Nonempty := by
      by_contra hne
      rw [Finset.not_nonempty_iff_eq_empty.mp hne] at hsum1
      simp at hsum1
      linarith [Real.rpow_pos_of_pos hp0 (2 * h - b)]
    have hlt_sum : ∑ v ∈ S, p ^ (l v) < ∑ v ∈ S, p ^ (h - r - b) * (p / d) ^ (k v) :=
      Finset.sum_lt_sum_of_nonempty hS_ne hpt
    have hprod : ∑ v ∈ S, p ^ (h - r - b) * (p / d) ^ (k v) ≤ p ^ (2 * h - b) := by
      rw [← Finset.mul_sum]
      calc p ^ (h - r - b) * ∑ v ∈ S, (p / d) ^ (k v)
          ≤ p ^ (h - r - b) * p ^ (h + r) :=
            mul_le_mul_of_nonneg_left hsum2 (Real.rpow_pos_of_pos hp0 _).le
        _ = p ^ ((h - r - b) + (h + r)) := (Real.rpow_add hp0 _ _).symm
        _ = p ^ (2 * h - b) := by congr 1; ring
    linarith
  obtain ⟨v, hv, hbound⟩ := hex
  refine ⟨v, hv, hbound, ?_⟩
  rw [le_div_iff₀ halpha_pos]
  have hhl : 0 ≤ h - l v := sub_nonneg.mpr (hl v hv)
  have h1 : (h - l v) * (1 - Real.log d / Real.log p) ≤ h - l v :=
    mul_le_of_le_one_right hhl halpha_le
  nlinarith

/-- **Chernoff/Binomial volume bound (used in Theorem 20.1):**
For `1 ≤ k ≤ b`, `∑_{j = 0}^k C(b, j) ≤ (e * b / k)^k`. -/
theorem binomial_sum_chernoff_bound {b k : ℕ} (hk : 1 ≤ k) (hkb : k ≤ b) :
    (∑ j ∈ Finset.range (k + 1), (b.choose j : ℝ)) ≤
      (Real.exp 1 * (b : ℝ) / (k : ℝ)) ^ k := by
  have hk_pos : (0 : ℝ) < (k : ℝ) := Nat.cast_pos.mpr (by omega)
  have hb_pos : (0 : ℝ) < (b : ℝ) := Nat.cast_pos.mpr (by omega)
  set x : ℝ := (k : ℝ) / (b : ℝ)
  have hx_pos : 0 < x := div_pos hk_pos hb_pos
  have hx_le1 : x ≤ 1 := (div_le_one hb_pos).mpr (Nat.cast_le.mpr hkb)
  have h1 : x ^ k * (∑ j ∈ Finset.range (k + 1), (b.choose j : ℝ)) ≤
      ∑ j ∈ Finset.range (k + 1), (b.choose j : ℝ) * x ^ j := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro j hj
    have hjk : j ≤ k := Nat.lt_succ_iff.mp (Finset.mem_range.mp hj)
    have hpow : x ^ k ≤ x ^ j := pow_le_pow_of_le_one hx_pos.le hx_le1 hjk
    rw [mul_comm]
    exact mul_le_mul_of_nonneg_left hpow (Nat.cast_nonneg _)
  have h2 : ∑ j ∈ Finset.range (k + 1), (b.choose j : ℝ) * x ^ j ≤ (1 + x) ^ b := by
    rw [add_comm 1 x, add_pow]
    have hsub : Finset.range (k + 1) ⊆ Finset.range (b + 1) :=
      Finset.range_mono (by omega)
    calc ∑ j ∈ Finset.range (k + 1), (b.choose j : ℝ) * x ^ j
        = ∑ j ∈ Finset.range (k + 1), x ^ j * 1 ^ (b - j) * (b.choose j : ℝ) := by
            apply Finset.sum_congr rfl; intro j _; ring
      _ ≤ ∑ j ∈ Finset.range (b + 1), x ^ j * 1 ^ (b - j) * (b.choose j : ℝ) := by
            apply Finset.sum_le_sum_of_subset_of_nonneg hsub
            intro j _ _; positivity
  have h3 : (1 + x) ^ b ≤ Real.exp (k : ℝ) := by
    have h1x : 1 + x ≤ Real.exp x := by linarith [Real.add_one_le_exp x]
    calc (1 + x) ^ b ≤ (Real.exp x) ^ b := pow_le_pow_left₀ (by linarith) h1x b
      _ = Real.exp ((b : ℝ) * x) := by rw [← Real.exp_nat_mul]
      _ = Real.exp (k : ℝ) := by
          congr 1
          dsimp [x]
          field_simp [hb_pos.ne']
  have h4 : Real.exp (k : ℝ) = (Real.exp 1) ^ k := by
    rw [← Real.exp_nat_mul, mul_one]
  have hcomb : x ^ k * (∑ j ∈ Finset.range (k + 1), (b.choose j : ℝ)) ≤ (Real.exp 1) ^ k :=
    le_trans h1 (le_trans h2 (h4 ▸ h3))
  have hx_pow_pos : 0 < x ^ k := pow_pos hx_pos k
  calc ∑ j ∈ Finset.range (k + 1), (b.choose j : ℝ)
      ≤ (Real.exp 1) ^ k / x ^ k := (le_div_iff₀' hx_pow_pos).mpr hcomb
    _ = (Real.exp 1 / x) ^ k := (div_pow _ _ _).symm
    _ = (Real.exp 1 * (b : ℝ) / (k : ℝ)) ^ k := by
        congr 1
        dsimp [x]
        field_simp [hb_pos.ne', hk_pos.ne']

/-- **Theorem 20.1 (Single-row address storage lower bound):**
If `b` bits serve `M^q` point indicators via degree-`≤ qD` polynomials
(`1 ≤ q`, `1 ≤ D`, `qD ≤ b`, `M ≥ 1`), then `b ≥ (qD / e) * M^(1/D)`. -/
theorem address_storage_lower_bound {b q D : ℕ} {M : ℝ}
    (hq : 1 ≤ q) (hD : 1 ≤ D) (hM : 1 ≤ M) (hqDb : q * D ≤ b)
    (hbin : M ^ q ≤ ∑ j ∈ Finset.range (q * D + 1), (b.choose j : ℝ)) :
    ((q * D : ℕ) : ℝ) / Real.exp 1 * M ^ (1 / (D : ℝ)) ≤ (b : ℝ) := by
  have hk : 1 ≤ q * D := Nat.mul_pos (by omega) (by omega)
  have hchern := binomial_sum_chernoff_bound hk hqDb
  have hle : M ^ q ≤ (Real.exp 1 * (b : ℝ) / ((q * D : ℕ) : ℝ)) ^ (q * D) :=
    le_trans hbin hchern
  have hM0 : 0 < M := by linarith
  have hq0 : (0 : ℝ) < (q : ℝ) := Nat.cast_pos.mpr (by omega)
  have hD0 : (0 : ℝ) < (D : ℝ) := Nat.cast_pos.mpr (by omega)
  have hk0 : (0 : ℝ) < ((q * D : ℕ) : ℝ) := Nat.cast_pos.mpr (by omega)
  have hbase_nonneg : 0 ≤ Real.exp 1 * (b : ℝ) / ((q * D : ℕ) : ℝ) := by positivity
  have hstep : (M ^ (1 / (D : ℝ))) ^ (q * D) ≤
      (Real.exp 1 * (b : ℝ) / ((q * D : ℕ) : ℝ)) ^ (q * D) := by
    have hpow_eq : (M ^ (1 / (D : ℝ))) ^ (q * D) = M ^ q := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul hM0.le]
      have : (1 / (D : ℝ)) * ((q * D : ℕ) : ℝ) = (q : ℝ) := by
        push_cast
        field_simp [hD0.ne']
      rw [this, Real.rpow_natCast]
    rwa [hpow_eq]
  have hroot : M ^ (1 / (D : ℝ)) ≤ Real.exp 1 * (b : ℝ) / ((q * D : ℕ) : ℝ) := by
    by_contra hlt
    push_neg at hlt
    have hgt := pow_lt_pow_left₀ hlt hbase_nonneg (by omega : q * D ≠ 0)
    linarith
  have hmul := (le_div_iff₀ hk0).mp hroot
  have hexp : 0 < Real.exp 1 := Real.exp_pos 1
  rw [div_mul_eq_mul_div, div_le_iff₀ hexp]
  linarith

end OneIntegerComplexity
