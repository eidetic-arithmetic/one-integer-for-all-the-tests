import Mathlib.Tactic
import OneIntegerComplexity.CongruenceAndCRT
import OneIntegerComplexity.WeightedMomentsAndClassification
import OneIntegerComplexity.WitnessCompilerAndPropagation
import OneIntegerComplexity.DecodingAndStorageBounds

/-!
# Explicit External Complexity Hypotheses (`V`, `F`, `O`, `E`)

Following the staging release model, zero custom `axiom` declarations appear
anywhere in this library. The four external complexity inputs used for the
conditional asymptotic lower bounds in *One Integer for All the Tests* are
encoded strictly as explicit typed `Prop` fields inside
`SimultaneousComplexityModel`:

- **`V` (Batched list-distinctness volume, OpenAI Nov. 24, 2026, Thm. 2.2):**
  Any trivalent binary-index tensor network over a fixed finite field computing
  `D_h^{⊗ t}` has volume exceeding `t * N * h^σ`.
- **`F` (Robust finite Fourier feedback bound, OpenAI Nov. 24, 2026, Thm. 1.2):**
  Any unique-solution binary linear feedback decomposition of the batched Walsh
  transform on `h = J * N` coordinates with rank error `≤ β * h` (and allowed
  sparse error) requires at least `c * h * √(log₂ N)` scalar states.
- **`O` (Border circuit lower bounds for `HC_n` and `per_n`, OpenAI Nov. 24,
  2026, Thm. 1.1):** Degree-component border circuit complexity of `HC_n`
  (every characteristic) and `per_n` (characteristic ≠ 2) is at least
  `exp(c * L(n))`, where `L(n) = (log n)² / (log log n)²`.
- **`E` (Complex component extraction):** If a complex polynomial system of
  circuit size `S` has an irreducible component dominating the input space on
  which a distinguished coordinate equals a degree-`d` polynomial `f`, then `f`
  has complex border size `poly(S + d + 1)`.
-/

namespace OneIntegerComplexity

/-- Typed container for the four external complexity inputs `V`, `F`, `O`, `E`
and their domain-specific asymptotic interfaces. Passing an instance of this
structure as an explicit theorem hypothesis keeps every conditional result
completely axiom-free. -/
structure SimultaneousComplexityModel where
  /-- Input scale parameters for batched list distinctness (`t`, `N`, `h`) and
  propagated system length `L`. -/
  t : ℕ
  N : ℕ
  h_list : ℝ
  sigma : ℝ
  h_sigma : 0 < sigma
  /-- Circuit size lower bound function `s_bool` for unrestricted Boolean solvers
  and `G_qbf` for three-block semantic universal-reduction refutations. -/
  s_bool : ℝ
  G_qbf : ℝ
  /-- **External input `V` (Batched list-distinctness volume):**
  If a circuit or strategy reduces to deciding `D_h^{⊗ t}` via binary-solution
  checking at quota strictly below `2/17` (i.e., `17 * quota < 2 * L`), then
  its size satisfies the superlinear lower bound `Ω(t * N * h^σ)`. -/
  V_list_distinctness :
    ∀ {B g_and g_pin quota : ℕ},
      1 ≤ B → g_and ≤ B → g_pin ≤ B →
      (let L := 2 * B + 9 * g_and + 3 * g_pin + 3
       17 * quota < 2 * L) →
      (t : ℝ) * (N : ℝ) * h_list ^ sigma ≤ s_bool ∧
      (t : ℝ) * (N : ℝ) * h_list ^ sigma ≤ G_qbf
  /-- Parameters for batched Walsh Fourier decoding (`h_walsh`, `N_walsh`, `β`, `c_F`). -/
  h_walsh : ℝ
  N_walsh : ℝ
  beta : ℝ
  c_F : ℝ
  s_walsh_mod9 : ℝ
  s_walsh_one_digit : ℝ
  /-- **External input `F` (Robust finite Fourier feedback bound):**
  Whenever the extracted linear feedback error has rank at most `β * h_walsh`,
  the decoder size is at least `c_F * h_walsh * √(log₂ N_walsh)`. -/
  F_walsh_feedback :
    ∀ {rankErr : ℝ},
      rankErr ≤ beta * h_walsh →
      c_F * h_walsh * Real.sqrt (Real.log N_walsh / Real.log 2) ≤ s_walsh_mod9
  /-- One-digit version of `F` when the bounded-degree defect bound `u + (r+b)/(1 - log_p d)`
  stays within `β * h_walsh`. -/
  F_walsh_one_digit :
    ∀ {u defect : ℝ},
      u + defect ≤ beta * h_walsh →
      c_F * h_walsh * Real.sqrt (Real.log N_walsh / Real.log 2) ≤ s_walsh_one_digit
  /-- Parameters for Hamiltonian cycle storage threshold (`k` independent blocks,
  data dimension `h_ham`, storage surplus `r_ham`, and border threshold `B_O`). -/
  k_blocks : ℕ
  h_ham : ℕ
  r_ham : ℕ
  B_O : ℝ
  /-- Border circuit complexity of each independent Hamiltonian block `i : Fin k_blocks`. -/
  borderSizeHC : Fin k_blocks → ℝ
  /-- Decoder circuit size at width `h_ham + r_ham` for large moduli. -/
  s_ham_decoder : ℝ
  /-- Minimum alphabet size needed for polynomial-size computation of the first
  `m` weighted moments on bit matrices (`m ∈ {1, 2, 3}`). -/
  minMomentAlphabet : ℕ → ℕ
  /-- **External input `O` (Border circuit lower bound for `HC_n` and `per_n`):**
  Every independent Hamiltonian block has border complexity at least `B_O`,
  and linear recovery of `per_n` from moments `1..m` rules out polynomial-size
  computation below the exact algebraic threshold. -/
  O_border_lower_bound : ∀ i : Fin k_blocks, B_O ≤ borderSizeHC i
  O_moment_alphabet_thresholds :
    minMomentAlphabet 1 = 4 ∧ minMomentAlphabet 2 = 5 ∧ minMomentAlphabet 3 = 6
  /-- **External input `E` (Complex component extraction):**
  Given a maximal dense free-parameter set `S ⊆ Fin k_blocks` of size `|S| ≤ r_ham`,
  every omitted block `i ∉ S` is extracted with border size bounded by the decoder
  budget `s_ham_decoder` (normalized to the same scale as `B_O`). -/
  E_complex_extraction :
    ∀ (S : Finset (Fin k_blocks)),
      h_ham + S.card ≤ h_ham + r_ham →
      ∀ i : Fin k_blocks, i ∉ S → borderSizeHC i ≤ s_ham_decoder

end OneIntegerComplexity
