import OnePower.Bounds

/-!
A single recurrence range, with one outer range member. Every inner range
member is bounded by it. Each extra guard is a comparison of fixed linear
expressions, and the paired reading has no existential quantifier.
-/

open PresburgerPowers
namespace OnePower

variable {a b i j n : ℕ} {u v z : ℚ}

def term (a b n : ℕ) : ℚ := (a : ℚ)^n + (b : ℚ)^n
def member (a b : ℕ) (x : ℚ) := ∃ n, x = term a b n

theorem increasing (hb : 1 < b) (hab : b < a) : StrictMono (term a b) := by
  have aq : (1 : ℚ) < a := by exact_mod_cast (hb.trans hab)
  have bq : (1 : ℚ) < b := by exact_mod_cast hb
  exact fun _ _ h => add_lt_add (pow_lt_pow_right₀ aq h) (pow_lt_pow_right₀ bq h)

/-- Test adjacency in the range by two strict inequalities. -/
theorem successive (hb : 1 < b) (hab : b < a) :
    term a b i < term a b j ∧ term a b j < (a : ℚ) * term a b i ↔ j = i+1 := by
  have mono := increasing hb hab
  have ab : (b : ℚ) < a := by exact_mod_cast hab
  have aa : (2 : ℚ) ≤ a := by exact_mod_cast (show 2 ≤ a by omega)
  have bb : (0 : ℚ) < b := by exact_mod_cast (show 0 < b by omega)
  constructor
  · rintro ⟨lt, hi⟩
    have ij := mono.lt_iff_lt.mp lt
    by_contra hne
    have gap := (mono.monotone (show i+2 ≤ j by omega)).trans_lt hi
    have p : (b : ℚ)^i ≤ (a : ℚ)^i := pow_le_pow_left₀ bb.le ab.le _
    have t := mul_le_mul_of_nonneg_right aa (by positivity : (0 : ℚ) ≤ (a : ℚ)^i)
    have m := mul_le_mul_of_nonneg_left (show (a : ℚ)^i + (b : ℚ)^i ≤ (a : ℚ)^(i+1) by
      rw [pow_succ']; linarith) (by positivity : (0 : ℚ) ≤ a)
    apply gap.not_ge
    unfold term
    exact m.trans ((pow_succ' (a : ℚ) (i+1)).symm.le.trans (le_add_of_nonneg_right (by positivity)))
  · rintro rfl
    refine ⟨mono (by omega), ?_⟩
    unfold term
    rw [pow_succ', pow_succ', mul_add]
    exact add_lt_add_right (mul_lt_mul_of_pos_right ab (by positivity)) _

/-- True requests a power of a and false requests a power of b. -/
def read (a b : ℕ) (side : Bool) (u v : ℚ) : ℚ :=
  if side then (v - b*u) / ((a : ℚ)-b) else (a*u-v) / ((a : ℚ)-b)

theorem read_term (hab : b < a) (side : Bool) (i : ℕ) :
    read a b side (term a b i) (term a b (i+1)) = ((if side then a else b : ℕ) : ℚ)^i := by
  have h : (a : ℚ) - b ≠ 0 := sub_ne_zero.mpr (by exact_mod_cast hab.ne')
  cases side <;> simp only [term, read, pow_succ, Bool.false_eq_true, ↓reduceIte] <;>
    rw [div_eq_iff h] <;> ring

def pair (a b : ℕ) (z u v : ℚ) :=
  member a b u ∧ member a b v ∧ u ≤ z ∧ v ≤ z ∧ u < v ∧ v < (a : ℚ)*u

theorem pair_iff (hb : 1 < b) (hab : b < a) :
    pair a b (term a b (n+1)) u v ↔ ∃ i ≤ n, u = term a b i ∧ v = term a b (i+1) := by
  have mono := increasing hb hab
  constructor
  · rintro ⟨⟨i,rfl⟩,⟨j,rfl⟩,_,vj,h⟩
    obtain rfl := (successive hb hab).mp h
    exact ⟨i, Nat.le_of_succ_le_succ (mono.le_iff_le.mp vj),rfl,rfl⟩
  · rintro ⟨i,hi,rfl,rfl⟩
    exact ⟨⟨_,rfl⟩,⟨_,rfl⟩,mono.monotone (by omega), mono.monotone (by omega),
      (successive hb hab).mpr rfl⟩

abbrev Query := Bool → (ℚ → Prop) → Prop
def byPowers (a b : ℕ) (X : ℚ) : Query :=
  fun side P => ∀ r, IsPow (if side then a else b) r → r ≤ X → P r

def byPairs (a b : ℕ) (z X : ℚ) : Query :=
  fun side P => ∀ u v, pair a b z u v → read a b side u v ≤ X → P (read a b side u v)

/-- Every required power has a representative pair within the single bound.
The inequality on the extracted value is necessary for the larger base. -/
theorem same_queries (hb : 1 < b) (hab : b < a) (n : ℕ) :
    byPairs a b (term a b (n+1)) ((b : ℚ)^n) = byPowers a b ((b : ℚ)^n) := by
  funext side P
  apply propext
  have bq : (1 : ℚ) < b := by exact_mod_cast hb
  have hh : (b : ℚ) ≤ ((if side then a else b : ℕ) : ℚ) := by
    exact_mod_cast (show b ≤ (if side then a else b) by split <;> omega)
  constructor
  · intro p r hr hle
    obtain ⟨i, rfl⟩ := hr
    have hi := (pow_le_pow_iff_right₀ bq).mp
      ((pow_le_pow_left₀ (by positivity) hh i).trans hle)
    have h := p _ _ ((pair_iff hb hab).mpr ⟨i,hi,rfl,rfl⟩)
    rw [read_term hab] at h
    exact h hle
  · intro p u v huv hle
    obtain ⟨i,_,rfl,rfl⟩ := (pair_iff hb hab).mp huv
    rw [read_term hab] at hle ⊢
    exact p _ ⟨_,rfl⟩ hle

/-- The binder Q is instantiated with either one bounded universal power
or a pair of bounded universal range members. -/
def ten (a b k : ℕ) (Q : Query) (φ : MatrixTest) (F : ℚ) : Prop :=
  Q true fun A => Q false fun C => Q false fun T =>
    Det a b F A C → 1 ≤ A-F-C ∧ (T ≤ A-F-C ∧ A-F-C < b*T →
      Q false fun y => Q false fun c => Q false fun d => Q false fun e =>
        Q false fun l => Q true fun z => Q true fun w =>
          φ ![(b : ℚ)^k*T,F,y,c,d,e,l,z,w])

theorem ten_iff (a b k : ℕ) (X F : ℚ) (φ : MatrixTest) :
    ten a b k (byPowers a b X) φ F ↔ checkTen a b k (· ≤ X) φ F := by
  constructor
  · intro h A C T ha hc ht ax cx tx det
    have p := h A ha ax C hc cx T ht tx det
    exact ⟨p.1, fun g y c d e l z w hy hc hd he hl hz hw iy ic id ie il iz iw =>
      p.2 g y hy iy c hc ic d hd id e he ie l hl il z hz iz w hw iw⟩
  · intro h A ha ax C hc cx T ht tx det
    have p := h A C T ha hc ht ax cx tx det
    exact ⟨p.1, fun g y hy iy c hc ic d hd id e he ie l hl il z hz iz w hw iw =>
      p.2 g y c d e l z w hy hc hd he hl hz hw iy ic id ie il iz iw⟩

/-- The witness z has a predecessor u since z ≥ U_(h+1). Query that u
universally and then use ten pairs. -/
def sums (a b k h : ℕ) (φ : MatrixTest) : Prop :=
  ∃ z, member a b z ∧ term a b (h+1) ≤ z ∧
    ∀ u, pair a b z u z →
      let X := read a b false u z
      ten a b k (byPairs a b z X) φ (X / (b : ℚ)^h)

theorem sums_iff_bounded (hb : 1 < b) (hab : b < a) (k h : ℕ) (φ : MatrixTest) :
    sums a b k h φ ↔ bounded a b k h φ := by
  have mono := increasing hb hab
  have bq : (1 : ℚ) < b := by exact_mod_cast hb
  constructor
  · rintro ⟨_,⟨j,rfl⟩,hz,p⟩
    have hj := mono.le_iff_le.mp hz
    obtain ⟨n,rfl⟩ : ∃ n, j = n+1 := ⟨j-1, by omega⟩
    have t := p _ ((pair_iff hb hab).mpr ⟨n,le_rfl,rfl,rfl⟩)
    simp only [read_term hab, Bool.false_eq_true, ↓reduceIte, same_queries hb hab] at t
    exact ⟨_, ⟨n,rfl⟩, pow_le_pow_right₀ bq.le (by omega), (ten_iff _ _ _ _ _ _).mp t⟩
  · rintro ⟨_,⟨n,rfl⟩,hx,p⟩
    have hn := (pow_le_pow_iff_right₀ bq).mp hx
    refine ⟨_, ⟨n+1,rfl⟩, mono.monotone (Nat.succ_le_succ hn), ?_⟩
    intro u hpair
    obtain ⟨i,_,rfl,he⟩ := (pair_iff hb hab).mp hpair
    have hni := Nat.succ.inj (mono.injective he)
    subst i
    simp only [read_term hab, Bool.false_eq_true, ↓reduceIte, same_queries hb hab]
    exact (ten_iff _ _ _ _ _ _).mpr p

end OnePower
