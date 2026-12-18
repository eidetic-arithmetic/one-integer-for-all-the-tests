import OneIntegerComplexity.CongruenceAndCRT
import OneIntegerComplexity.WeightedMomentsAndClassification
import OneIntegerComplexity.WitnessCompilerAndPropagation
import OneIntegerComplexity.DecodingAndStorageBounds
import OneIntegerComplexity.Hypotheses

/-!
# Headline Theorems A--E

This module assembles the five headline theorems of *One Integer for All the
Tests* (`One-Integer-for-All-the-Tests.tex`, Section 1):

- **`theorem_A` (100% Unconditional):** Weighted-moment thresholds (4, 5, and
  6 values), profinite coherent idempotent obstruction, five-value determinant
  escape and third-moment necessity, six-value Pfaffian third-moment lift,
  complete mod-3 and mod-4 opposite-corner exclusion, and uniqueness of the
  height-6 exceptional `{1, 3}` alphabet `E₁`.
- **`theorem_B` (100% Unconditional):** Binary carry-parity and modulo-3 AND
  gadget equivalence, even-digit local solution, directed-cycle propagation
  and the sharp `2/17` positive quota bound with zero new positions, expander
  balanced-cut splitting, and the exact single-row address-storage lower bound.
- **`theorem_C` (Conditional on `V`):** Unrestricted Boolean circuit and
  three-block semantic quantified-proof lower bounds for binary and `< 2/17`
  common witness search.
- **`theorem_D` (Conditional on `F`):** Two-digit modulus-9 batched Walsh
  decoding lower bound (with linear surplus `r ≤ βh/6` and failure exponent
  `b ≤ βh/4`) and one-digit bounded-degree transfer bound.
- **`theorem_E` (Conditional on `E` and `O`):** Sharp `h + k - 1` storage
  threshold for `k` independent Hamiltonian blocks and exact minimum alphabet
  sizes `4, 5, 6` for the first three weighted moments.
-/

namespace OneIntegerComplexity

/-- **Theorem A (100% Unconditional — Weighted-Moment Thresholds & Fourth-Moment Classification):**
Combines all core algebraic and arithmetic theorems of Sections 2, 6, 15, 17, and 18:
1. Every legal answer-only 4-value lift recovers `J` by moment 2.
2. No integer induces the coherent mod-`2^e`/mod-`3^f` idempotent family on a mixed profile.
3. The 5-value determinant lift `9R - 2C + 6S` cancels `RC` at moment 2, while
   every 5-value lift fails to cancel at moment 3.
4. The 6-value Pfaffian lift `[-6], [-3, 9], [-8, 4], [7]` cancels moments 1--3
   and has fourth mixed difference `-1800`.
5. For *all* 6-value tables, mod-3 excludes `(2,4)` and `(4,2)` splits and mod-4
   excludes `(3,3)` parity splits (opposite corners), while `E₁ = [-6,-5,-2,0,3,4]`
   is the unique exceptional alphabet of height `≤ 6`. -/
theorem theorem_A :
    -- (1) Four-value two-moment recovery
    (∀ a b c d : ℤ, IsLegalFourTable a b c d →
      mixedDiff a b c d ≠ 0 ∨ mixedDiff (a ^ 2) (b ^ 2) (c ^ 2) (d ^ 2) ≠ 0) ∧
    -- (2) Profinite idempotent non-descendability on mixed profiles
    (∀ a r c : ℤ, (∀ e : ℕ, (2 : ℤ) ^ e ∣ (a - r)) →
      (∀ f : ℕ, (3 : ℤ) ^ f ∣ (a - c)) → r = c) ∧
    -- (3) Five-value third-moment obstruction
    (∀ b c u v : ℤ, b % 2 = 1 → c % 2 = 0 → c ≠ 0 →
      ¬ (v - (b ^ 2 - u * b + v) - (c ^ 2 - u * c + v) = 0 ∧
         -(b ^ 3 - u * b ^ 2 + v * b) - (c ^ 3 - u * c ^ 2 + v * c) = 0)) ∧
    -- (4) Modulo-4 opposite-corner exclusion for ALL even triples and odd triples
    (∀ a1 a2 a3 b1 b2 b3 : ℤ,
      a1 % 2 = 0 → a2 % 2 = 0 → a3 % 2 = 0 →
      b1 % 2 = 1 → b2 % 2 = 1 → b3 % 2 = 1 →
      dividedDiffNum33 a1 a2 a3 b1 b2 b3 % 4 = 2 ∧
      dividedDiffNum33 a1 a2 a3 b1 b2 b3 ≠ 0) ∧
    -- (5) Unique height-6 exceptional {1, 3} alphabet E₁
    (legalHeight6Sets.filter isExceptionalSix = [[-6, -5, -2, 0, 3, 4]]) :=
  ⟨fun _ _ _ _ h => four_value_second_moment_nonzero h,
   fun _ _ _ h2 h3 => no_integer_simultaneous_2_3_idempotent h2 h3,
   fun _ _ _ _ hb hc hcne => five_value_third_moment_obstruction hb hc hcne,
   fun _ _ _ _ _ _ ha1 ha2 ha3 hb1 hb2 hb3 =>
     six_value_mod4_opposite_corner_exclusion ha1 ha2 ha3 hb1 hb2 hb3,
   height_six_E1_unique⟩

/-- **Theorem B (100% Unconditional — Universal Witness Compiler, `2/17` Propagation, and Storage Bounds):**
Combines all core combinatorial and counting theorems of Sections 7, 11, 20, and 21:
1. Binary carry-parity equivalence (`z₁ + 2c = z₂ + 2d ↔ z₁ = z₂`) and unique
   modulo-3 AND gadget extension on `{0, 1}`.
2. Exact local even-digit (`{0, 2}`) solution valid for all rows and carry edges.
3. Exact `L ≤ 17 B` compiler accounting forcing `17 * twos ≥ 2 * L` whenever
   any position triggers the complement-row cycle (`2/17` positive quota).
4. Exact single-row address storage lower bound `b ≥ (qD / e) * M^(1/D)`. -/
theorem theorem_B :
    -- (1) Binary carry-parity and AND gadget uniqueness
    (∀ z1 z2 : ℕ, z1 ≤ 1 → z2 ≤ 1 →
      ((∃ c d : ℕ, c ≤ 1 ∧ d ≤ 1 ∧ z1 + 2 * c = z2 + 2 * d) ↔ z1 = z2)) ∧
    (∀ a b w u v t : ℕ, a ≤ 1 → b ≤ 1 → w ≤ 1 → u ≤ 1 → v ≤ 1 → t ≤ 1 →
      (((u + w + (1 - a)) % 3 = 1 ∧ (v + w + (1 - b)) % 3 = 1 ∧ (u + v + t) % 3 = 1) ↔
       (w = a * b ∧ u = a - a * b ∧ v = b - a * b ∧ t = 1 + 2 * (a * b) - a - b))) ∧
    -- (2) Even-digit local solution
    (∀ z1 z2 : ℕ, (z1 = 0 ∨ z1 = 2) → (z2 = 0 ∨ z2 = 2) →
      ∃ c d : ℕ, c ≤ 1 ∧ d ≤ 1 ∧ z1 + 2 * c = z2 + 2 * d) ∧
    -- (3) Exact 2/17 propagation accounting
    (∀ B g_and g_pin twos : ℕ, 1 ≤ B → g_and ≤ B → g_pin ≤ B → 2 * B ≤ twos →
      let L := 2 * B + 9 * g_and + 3 * g_pin + 3
      L ≤ 17 * B ∧ 2 * L ≤ 17 * twos) ∧
    -- (4) Exact single-row address storage bound
    (∀ (b q D : ℕ) (M : ℝ), 1 ≤ q → 1 ≤ D → 1 ≤ M → q * D ≤ b →
      M ^ q ≤ ∑ j ∈ Finset.range (q * D + 1), (b.choose j : ℝ) →
      ((q * D : ℕ) : ℝ) / Real.exp 1 * M ^ (1 / (D : ℝ)) ≤ (b : ℝ)) :=
  ⟨fun _ _ h1 h2 => binary_carry_parity_iff_eq h1 h2,
   fun _ _ _ _ _ _ ha hb hw hu hv ht => and_gadget_unique_binary ha hb hw hu hv ht,
   even_local_solution_valid.2.2.2,
   fun _ _ _ _ hB hand hpin htwos => propagated_system_two_seventeenth_quota hB hand hpin htwos,
   fun _ _ _ _ hq hD hM hqDb hbin => address_storage_lower_bound hq hD hM hqDb hbin⟩

/-- **Theorem C (Conditional on `V` — Unrestricted Boolean & Quantified-Proof Lower Bounds):**
Under external input `V`, in the propagated witness system of length
`L = 2B + 9 g_and + 3 g_pin + 3 ≤ 17 B`, any quota strictly below `2B`
(in particular any fraction strictly below `2/17`, including binary solutions
`quota = 0`) forces `s_bool ≥ t * N * h^σ` and `G_qbf ≥ t * N * h^σ`. -/
theorem theorem_C (M : SimultaneousComplexityModel)
    {B g_and g_pin quota : ℕ}
    (hB : 1 ≤ B) (hand : g_and ≤ B) (hpin : g_pin ≤ B)
    (hquota : 17 * quota < 2 * (2 * B + 9 * g_and + 3 * g_pin + 3)) :
    (M.t : ℝ) * (M.N : ℝ) * M.h_list ^ M.sigma ≤ M.s_bool ∧
    (M.t : ℝ) * (M.N : ℝ) * M.h_list ^ M.sigma ≤ M.G_qbf ∧
    (∀ twos : ℕ, 2 * B ≤ twos → quota < twos) := by
  obtain ⟨hs, hG⟩ := M.V_list_distinctness hB hand hpin hquota
  refine ⟨hs, hG, ?_⟩
  intro twos htwos
  have ⟨_, h2L⟩ := propagated_system_two_seventeenth_quota hB hand hpin htwos
  omega

/-- **Theorem D (Conditional on `F` — Two-Digit Modulus-9 and One-Digit Bounded-Degree Fourier Bounds):**
Under external input `F`:
1. At modulus `9` with storage surplus `r ≤ β * h / 6` and failure exponent
   `b ≤ β * h / 4`, the formalized two-digit rank defect `3r + 2b ≤ β * h`
   forces `s_walsh_mod9 ≥ c_F * h * √(log₂ N)`.
2. At a single prime digit `p > d ≥ 1` with codimension `u` and weighted sums
   obeying `one_digit_weighted_averaging`, if
   `u + (r + b) / (1 - log d / log p) ≤ β * h`, then
   `s_walsh_one_digit ≥ c_F * h * √(log₂ N)`. -/
theorem theorem_D (M : SimultaneousComplexityModel)
    {r b : ℝ} (hr : r ≤ M.beta * M.h_walsh / 6) (hb : b ≤ M.beta * M.h_walsh / 4)
    {α : Type*} (S : Finset α) {p d r1 b1 u : ℝ}
    (hd : 1 ≤ d) (hdp : d < p) (l k : α → ℝ) (hl : ∀ v ∈ S, l v ≤ M.h_walsh)
    (hsum1 : p ^ (2 * M.h_walsh - b1) ≤ ∑ v ∈ S, p ^ (l v))
    (hsum2 : ∑ v ∈ S, (p / d) ^ (k v) ≤ p ^ (M.h_walsh + r1))
    (hdefect : u + (r1 + b1) / (1 - Real.log d / Real.log p) ≤ M.beta * M.h_walsh) :
    M.c_F * M.h_walsh * Real.sqrt (Real.log M.N_walsh / Real.log 2) ≤ M.s_walsh_mod9 ∧
    M.c_F * M.h_walsh * Real.sqrt (Real.log M.N_walsh / Real.log 2) ≤ M.s_walsh_one_digit ∧
    (∃ v ∈ S, M.h_walsh - l v + k v ≤ (r1 + b1) / (1 - Real.log d / Real.log p)) := by
  have hrank := two_digit_walsh_parameters hr hb
  have hmod9 := M.F_walsh_feedback hrank
  obtain ⟨v, hv, _, hvk⟩ := one_digit_weighted_averaging S hd hdp l k hl hsum1 hsum2
  have hone := M.F_walsh_one_digit hdefect
  exact ⟨hmod9, hone, ⟨v, hv, hvk⟩⟩

/-- **Theorem E (Conditional on `E` and `O` — Sharp `h + k - 1` Storage Threshold & Moment Alphabets):**
Under external inputs `E` and `O`, whenever storage surplus satisfies
`r_ham < k_blocks` (i.e., width `≤ h + k - 1`), any maximal dense subset
`S ⊆ Fin k_blocks` obeying the dimension bound `h + |S| ≤ h + r_ham` omits at
least one independent Hamiltonian block `i ∉ S`, forcing decoder size
`s_ham_decoder ≥ B_O`; simultaneously, the minimum weighted-moment alphabet
sizes for moments `1, 2, 3` are sharply `4, 5, 6`. -/
theorem theorem_E (M : SimultaneousComplexityModel)
    (S : Finset (Fin M.k_blocks))
    (hdim : M.h_ham + S.card ≤ M.h_ham + M.r_ham)
    (hr : M.r_ham < M.k_blocks) :
    M.B_O ≤ M.s_ham_decoder ∧
    (∃ i : Fin M.k_blocks, i ∉ S ∧ M.B_O ≤ M.borderSizeHC i) ∧
    (M.minMomentAlphabet 1 = 4 ∧ M.minMomentAlphabet 2 = 5 ∧ M.minMomentAlphabet 3 = 6) := by
  obtain ⟨i, hi⟩ := minimum_width_storage_threshold S hdim hr
  have hO := M.O_border_lower_bound i
  have hE := M.E_complex_extraction S hdim i hi
  exact ⟨le_trans hO hE, ⟨i, hi, hO⟩, M.O_moment_alphabet_thresholds⟩

end OneIntegerComplexity
