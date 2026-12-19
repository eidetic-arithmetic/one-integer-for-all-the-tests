import OnePower.Sums
import PresburgerPowers.Corollary.Hard

/-!
A code is the exponent in the fixed multiplier together with a postfix
quantifier-free matrix over 9 inputs. The outer quantifiers and guard are
fixed templates. The compiler is primitive recursive. Floors in 'evaluate'
only coerce rational representations of integral values to Reid's integer
valuation type. There is no floor operation in an output formula.
-/

open PresburgerPowers
namespace OnePower

abbrev Code := ℕ × Formula

def evaluate (φ : Formula) : MatrixTest := fun v => φ.Holds (fun i => ⌊v i⌋)

def compile (a b : ℕ) (p : Program) : Code := (2 + p.R, Build.matrixF a b p)

def TrueOne (a b : ℕ) (c : Code) := one a b c.1 (evaluate c.2)
def TrueBounded (a b h : ℕ) (c : Code) := bounded a b c.1 h (evaluate c.2)
def TrueSums (a b h : ℕ) (c : Code) := sums a b c.1 h (evaluate c.2)

theorem compiler_primrec (a b : ℕ) : Primrec (compile a b) :=
  Primrec.pair
    (Primrec.nat_add.comp (Primrec.const 2)
      (Primrec.nat_max.comp (Primrec.const 2)
        (Primrec.nat_add.comp Primrec.list_length (Primrec.const 1))))
    (Build.matrix_primrec a b)

variable {a b h : ℕ}

private theorem cast_val {r : ℚ} (hr : IsPow b r) : (⌊r⌋ : ℤ) = r := by
  obtain ⟨n, rfl⟩ := hr
  have he : (b : ℚ)^n = (((b : ℤ)^n : ℤ) : ℚ) := by norm_cast
  rw [he, Int.floor_intCast]

private theorem matrix_correct (hb : 1 < b) (p : Program) (v : Fin 9 → ℚ)
    (hv : ∀ i, ((⌊v i⌋ : ℤ) : ℚ) = v i) :
    evaluate (Build.matrixF a b p) v ↔ PhiMatrix a b p.toMachine v := by
  obtain ⟨q,hq,hiff⟩ := Build.matrix_denotes a b (by omega) p (fun i => ⌊v i⌋) []
  unfold evaluate Formula.Holds
  rw [hq]
  rwa [show (fun i => ((⌊v i⌋ : ℤ) : ℚ)) = v from funext hv] at hiff

private theorem seven_correct (hb : 1 < b) (p : Program) (P : ℚ → Prop)
    {U F : ℚ} (hu : IsPow b U) (hf : IsPow b F) :
    checkSeven a b P (evaluate (Build.matrixF a b p)) U F ↔
      checkSeven a b P (PhiMatrix a b p.toMachine) U F := by
  unfold checkSeven
  apply forall_congr'; intro y
  apply forall_congr'; intro c
  apply forall_congr'; intro d
  apply forall_congr'; intro e
  apply forall_congr'; intro l
  apply forall_congr'; intro z
  apply forall_congr'; intro w
  refine imp_congr_ctx Iff.rfl fun hy => imp_congr_ctx Iff.rfl fun hc =>
    imp_congr_ctx Iff.rfl fun hd => imp_congr_ctx Iff.rfl fun he =>
      imp_congr_ctx Iff.rfl fun hl => imp_congr_ctx Iff.rfl fun hz =>
        imp_congr_ctx Iff.rfl fun hw => ?_
  have eqv := matrix_correct (a := a) hb p ![U,F,y,c,d,e,l,z,w] (by
    intro i
    fin_cases i
    · exact cast_val hu
    · exact cast_val hf
    · exact cast_val hy
    · exact cast_val hc
    · exact cast_val hd
    · exact cast_val he
    · exact cast_val hl
    · exact cast_val hz
    · exact cast_val hw)
  rw [eqv]

private theorem ten_correct (hb : 1 < b) (p : Program) (P : ℚ → Prop)
    {F : ℚ} (hf : IsPow b F) :
    checkTen a b (2 + p.R) P (evaluate (Build.matrixF a b p)) F ↔
      checkTen a b (2 + p.toMachine.R) P (PhiMatrix a b p.toMachine) F := by
  rw [show p.toMachine.R = p.R from rfl]
  have eqv : ∀ T, ∀ _ : IsPow b T,
      checkSeven a b P (evaluate (Build.matrixF a b p)) ((b : ℚ)^(2+p.R)*T) F ↔
      checkSeven a b P (PhiMatrix a b p.toMachine) ((b : ℚ)^(2+p.R)*T) F := by
    rintro _ ⟨n,rfl⟩
    exact seven_correct hb p P ⟨_,(pow_add _ _ _).symm⟩ hf
  unfold checkTen
  apply forall_congr'; intro A
  apply forall_congr'; intro C
  apply forall_congr'; intro T
  refine imp_congr_right fun _ => imp_congr_right fun _ => imp_congr_right fun ht =>
    imp_congr_right fun _ => imp_congr_right fun _ => imp_congr_right fun _ =>
      imp_congr_right fun _ => and_congr_right fun _ => imp_congr_right fun _ => eqv T ht

theorem one_compiled (ha : 1 < a) (hb : 1 < b) (p : Program) :
    TrueOne a b (compile a b p) ↔ Phi a b p.toMachine := by
  rw [← one_iff_phi ha hb]
  exact exists_congr fun _ => and_congr_right fun hf => ten_correct hb p unrestricted hf

theorem bounded_compiled (ha : 1 < a) (hb : 1 < b) (hh : padding a b h) (p : Program) :
    TrueBounded a b h (compile a b p) ↔ Phi a b p.toMachine := by
  rw [← bounded_iff_phi ha hb hh]
  refine exists_congr fun X => and_congr_right fun hx => and_congr_right fun hl => ?_
  have hf : IsPow b (X / (b : ℚ)^h) := by
    obtain ⟨n,rfl⟩ := hx
    have hb' : (1 : ℚ) < b := by exact_mod_cast hb
    have hn := (pow_le_pow_iff_right₀ hb').mp hl
    refine ⟨n-h, ?_⟩
    rw [div_eq_iff (pow_ne_zero _ (by linarith : (b : ℚ) ≠ 0)), ← pow_add,
      Nat.sub_add_cancel hn]
  exact ten_correct hb p (· ≤ X) hf

theorem sums_compiled (hb : 1 < b) (hab : b < a) (hh : padding a b h) (p : Program) :
    TrueSums a b h (compile a b p) ↔ Phi a b p.toMachine :=
  (sums_iff_bounded hb hab _ _ _).trans (bounded_compiled (hb.trans hab) hb hh p)

/-- One existential b-power, seven universal b-powers, and three universal a-powers. -/
theorem theorem_A (ha : 1 < a) (hb : 1 < b) (hi : MulIndependent a b)
    (hm : MatveevBound a b) (p : Program) :
    TrueOne a b (compile a b p) ↔ p.toMachine.Halts :=
  (one_compiled ha hb p).trans (phi_iff_halts a b ha hb hi hm _)

/-- The universal block is bounded by the single existential power. -/
theorem theorem_B (ha : 1 < a) (hb : 1 < b) (hi : MulIndependent a b)
    (hm : MatveevBound a b) (hh : padding a b h) (p : Program) :
    TrueBounded a b h (compile a b p) ↔ p.toMachine.Halts :=
  (bounded_compiled ha hb hh p).trans (phi_iff_halts a b ha hb hi hm _)

/-- One outer member of the recurrence range, 21 bounded universal members. -/
theorem theorem_C (hb : 1 < b) (hab : b < a) (hi : MulIndependent a b)
    (hm : MatveevBound a b) (hh : padding a b h) (p : Program) :
    TrueSums a b h (compile a b p) ↔ p.toMachine.Halts :=
  (sums_compiled hb hab hh p).trans (phi_iff_halts a b (hb.trans hab) hb hi hm _)

private theorem reduce (hM : MinskyHard) (P : Code → Prop)
    (hp : ∀ p, P (compile a b p) ↔ p.toMachine.Halts)
    (q : ℕ → Prop) (hq : REPred q) : ManyOneReducible q P := by
  obtain ⟨f,hf,hf'⟩ := hM q hq
  exact ⟨fun n => compile a b (f n), (compiler_primrec a b).to_comp.comp hf,
    fun n => (hf' n).trans (hp (f n)).symm⟩

theorem one_hard (ha : 1 < a) (hb : 1 < b) (hi : MulIndependent a b)
    (hm : MatveevBound a b) (hM : MinskyHard) (q : ℕ → Prop) (hq : REPred q) :
    ManyOneReducible q (TrueOne a b) :=
  reduce hM _ (theorem_A ha hb hi hm) q hq

theorem bounded_hard (ha : 1 < a) (hb : 1 < b) (hi : MulIndependent a b)
    (hm : MatveevBound a b) (hM : MinskyHard) (hh : padding a b h)
    (q : ℕ → Prop) (hq : REPred q) : ManyOneReducible q (TrueBounded a b h) :=
  reduce hM _ (theorem_B ha hb hi hm hh) q hq

theorem sums_hard (hb : 1 < b) (hab : b < a) (hi : MulIndependent a b)
    (hm : MatveevBound a b) (hM : MinskyHard) (hh : padding a b h)
    (q : ℕ → Prop) (hq : REPred q) : ManyOneReducible q (TrueSums a b h) :=
  reduce hM _ (theorem_C hb hab hi hm hh) q hq

end OnePower
