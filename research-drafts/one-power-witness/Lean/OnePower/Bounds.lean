import OnePower.Recovery

/-!
A finite search for the universal block. Unused variables are set to 1 in each
separate clause. No assertion about bounding the existential witness is made.
-/

open PresburgerPowers
namespace OnePower

variable {a b : ℕ} {M : Machine} {U F X : ℚ}

def room (a b : ℕ) (F X : ℚ) : Prop :=
  ((b : ℚ)^2 + b + 1) * ((a : ℚ) * F) ≤ X

private theorem allowances (ha : 1 < a) (hb : 1 < b) (hf : IsPow b F)
    (hx : room a b F X) :
    1 ≤ F ∧ F ≤ (a : ℚ) * F ∧ (a : ℚ) * F ≤ X ∧
      (b : ℚ) * ((a : ℚ) * F) + 1 ≤ X ∧
      (b : ℚ) * ((b : ℚ) * ((a : ℚ) * F) + 1) + 1 ≤ X := by
  have h1 := pow_ge_one hb hf
  have ha' : (1 : ℚ) ≤ a := by exact_mod_cast ha.le
  have hb' : (1 : ℚ) ≤ b := by exact_mod_cast hb.le
  have h2 : F ≤ (a : ℚ) * F := le_mul_of_one_le_left (by linarith) ha'
  have h3 := h1.trans h2
  have h4 := mul_le_mul_of_nonneg_left h3 (by positivity : (0 : ℚ) ≤ b)
  have h5 := mul_le_mul_of_nonneg_left h3 (by positivity : (0 : ℚ) ≤ (b : ℚ)^2)
  have hs := sq_nonneg (b : ℚ)
  unfold room at hx
  exact ⟨h1, h2, by linarith, by linarith, by linarith⟩

private theorem det_bounds {Y Z C : ℚ} (hy : 0 ≤ Y) (hyf : Y ≤ F)
    (hd : Det a b Y Z C) : C ≤ Z ∧ Z ≤ (a : ℚ) * F :=
  ⟨hd.2.2.1.trans (sub_le_self _ hy),
   hd.2.1.trans (mul_le_mul_of_nonneg_left hyf (by positivity))⟩

private theorem remainder_bound {Y Z C : ℚ} (hu : 0 ≤ U) (hy : 0 ≤ Y) (hc : 0 ≤ C)
    (q : Fin M.R) : rq b M U q Y Z C ≤ Z := by
  have hs : 0 ≤ S b M U q := by unfold S; positivity
  unfold rq
  linarith

/-- Each nontrivial antecedent in the seven-variable test has a bounded
instantiation. This holds for every pair of power witnesses. -/
theorem seven_bounded (ha : 1 < a) (hb : 1 < b) (hu : IsPow b U) (hf : IsPow b F)
    (hx : room a b F X) :
    checkSeven a b (· ≤ X) (PhiMatrix a b M) U F ↔ PhiAt a b M U F := by
  obtain ⟨h1,h2,h3,h4,h5⟩ := allowances ha hb hf hx
  have fx := h2.trans h3
  have ox := h1.trans fx
  have on := one_pow b
  have oa := one_pow a
  have hu0 : 0 ≤ U := zero_le_one.trans (pow_ge_one hb hu)
  have hf0 : 0 ≤ F := zero_le_one.trans h1
  constructor
  · intro p y c d e l hy hc hd he hl z w hz hw
    have cy : 0 ≤ c := zero_le_one.trans (pow_ge_one hb hc)
    have dy : 0 ≤ d := zero_le_one.trans (pow_ge_one hb hd)
    have ey : 0 ≤ e := zero_le_one.trans (pow_ge_one hb he)
    have yy : 0 ≤ y := zero_le_one.trans (pow_ge_one hb hy)
    refine ⟨(p 1 1 1 1 1 1 1 on on on on on oa oa ox ox ox ox ox ox ox).1, ?_, ?_, ?_⟩
    · rintro ⟨rfl, det⟩
      obtain ⟨cz, zf⟩ := det_bounds hf0 le_rfl det
      exact (p _ c 1 1 1 z 1 hf hc on on on hz oa fx (cz.trans (zf.trans h3))
        ox ox ox (zf.trans h3) ox).2.1 ⟨rfl,det⟩
    · rintro ⟨rfl, det, state, ds⟩
      obtain ⟨cz, zf⟩ := det_bounds hf0 le_rfl det
      have hr := (remainder_bound (b := b) hu0 hf0 cy M.halt).trans zf
      have dr := add_le_add_left (mul_le_mul_of_nonneg_left hr
        (by positivity : (0 : ℚ) ≤ b)) 1
      have dd := ds.2.1.trans dr
      have hrho : ρq b M U M.halt _ z c d ≤ (b : ℚ) * ((a : ℚ) * y) + 1 :=
        (sub_le_self _ dy).trans dr
      have ee := ds.2.2.2.trans (add_le_add_left (mul_le_mul_of_nonneg_left hrho
        (by positivity : (0 : ℚ) ≤ b)) 1)
      exact (p _ c d e 1 z 1 hf hc hd he on hz oa fx (cz.trans (zf.trans h3))
        (dd.trans h4) (ee.trans h5) ox (zf.trans h3) ox).2.2.1 ⟨rfl,det,state,ds⟩
    · intro q
      rintro ⟨uy, yf, det, det', pat⟩
      obtain ⟨cz,zf⟩ := det_bounds yy yf det
      obtain ⟨lw,wf⟩ := det_bounds cy (pat.2.1.le.trans yf) det'
      have de := pat.2.2.2.2.1.trans ((remainder_bound (b := b) hu0 yy cy q).trans (zf.trans h3))
      exact (p y c d e l z w hy hc hd he hl hz hw (yf.trans fx) (cz.trans (zf.trans h3))
        (by linarith) (by linarith) (lw.trans (wf.trans h3)) (zf.trans h3) (wf.trans h3)).2.2.2 q
          ⟨uy,yf,det,det',pat⟩
  · intro p y c d e l z w hy hc hd he hl hz hw _ _ _ _ _ _ _
    exact p y c d e l hy hc hd he hl z w hz hw

/-- At a fixed endpoint the bounded and unbounded tests agree. -/
theorem ten_bounded (ha : 1 < a) (hb : 1 < b) (hf : IsPow b F) (hx : room a b F X) :
    checkTen a b (2 + M.R) (· ≤ X) (PhiMatrix a b M) F ↔
      checkTen a b (2 + M.R) unrestricted (PhiMatrix a b M) F := by
  obtain ⟨h1,h2,h3,-,-⟩ := allowances ha hb hf hx
  have ox := h1.trans (h2.trans h3)
  have nonneg : 0 ≤ F := zero_le_one.trans h1
  have scaled : ∀ T, IsPow b T → IsPow b ((b : ℚ) ^ (2 + M.R) * T) := by
    rintro _ ⟨n,rfl⟩
    exact ⟨_, (pow_add _ _ _).symm⟩
  constructor
  · intro p A C T hA hC hT _ _ _ det
    obtain ⟨ca, af⟩ := det_bounds nonneg le_rfl det
    have ax := af.trans h3
    have cx := ca.trans ax
    refine ⟨(p A C 1 hA hC (one_pow b) ax cx ox det).1, ?_⟩
    intro ht
    have tx : T ≤ X := by linarith only [ht.1, ax, nonneg, pow_ge_one hb hC]
    exact seven_iff.mpr ((seven_bounded ha hb (scaled T hT) hf hx).mp
      ((p A C T hA hC hT ax cx tx det).2 ht))
  · intro p A C T hA hC hT _ _ _ det
    have u := p A C T hA hC hT trivial trivial trivial det
    exact ⟨u.1, fun ht => (seven_bounded ha hb (scaled T hT) hf hx).mpr
      (seven_iff.mp (u.2 ht))⟩

def padding (a b h : ℕ) := ((b : ℚ)^2 + b + 1) * a ≤ (b : ℚ)^h

theorem padding_exists (a : ℕ) (hb : 1 < b) : ∃ h, padding a b h := by
  have h : (1 : ℚ) < b := by exact_mod_cast hb
  obtain ⟨n, hn⟩ := pow_unbounded_of_one_lt (((b : ℚ)^2 + b + 1) * a) h
  exact ⟨n, hn.le⟩

/-- X is the only witness. The endpoint is X divided by a fixed constant. -/
def bounded (a b k h : ℕ) (φ : MatrixTest) : Prop :=
  ∃ X : ℚ, IsPow b X ∧ (b : ℚ)^h ≤ X ∧ checkTen a b k (· ≤ X) φ (X / (b : ℚ)^h)

theorem bounded_iff_phi (ha : 1 < a) (hb : 1 < b) {h : ℕ} (hh : padding a b h)
    (M : Machine) : bounded a b (2 + M.R) h (PhiMatrix a b M) ↔ Phi a b M := by
  rw [← one_iff_phi ha hb M]
  have bq : (1 : ℚ) < b := by exact_mod_cast hb
  have b0 : (0 : ℚ) < b := by linarith
  have pad : ∀ f, IsPow b f → room a b f ((b : ℚ)^h * f) := by
    intro f hf
    unfold room
    rw [← mul_assoc]
    exact mul_le_mul_of_nonneg_right hh (zero_le_one.trans (pow_ge_one hb hf))
  constructor
  · rintro ⟨X, ⟨n,rfl⟩, hx, p⟩
    have hn := (pow_le_pow_iff_right₀ bq).mp hx
    have hf : IsPow b ((b : ℚ)^n / (b : ℚ)^h) := by
      refine ⟨n-h, ?_⟩
      rw [div_eq_iff (by positivity : (b : ℚ)^h ≠ 0), ← pow_add, Nat.sub_add_cancel hn]
    have hroom := pad _ hf
    rw [mul_div_cancel₀ _ (by positivity : (b : ℚ)^h ≠ 0)] at hroom
    exact ⟨_, hf, (ten_bounded ha hb hf hroom).mp p⟩
  · rintro ⟨F, hf, p⟩
    refine ⟨(b : ℚ)^h * F, ?_, le_mul_of_one_le_right (by positivity) (pow_ge_one hb hf), ?_⟩
    · obtain ⟨n, rfl⟩ := hf
      exact ⟨_, (pow_add _ _ _).symm⟩
    · rw [mul_div_cancel_left₀ _ (by positivity : (b : ℚ)^h ≠ 0)]
      exact (ten_bounded ha hb hf (pad F hf)).mpr p

end OnePower
