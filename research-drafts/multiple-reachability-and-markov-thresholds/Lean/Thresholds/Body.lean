import Thresholds.Concrete
import Thresholds.Convex

/-!
The convex construction in coefficient space and its transport to the
specified 20-state chain. We use the sup norm for the coefficient ball.
The open input chart in the application already enforces positive,
ordered, separated coordinates.
-/

namespace Thresholds.Body
open Finset Matrix Thresholds.Dynamics ConvexWindows

noncomputable section
variable {r k : ℕ} {δ : ℝ} {O : Set (Fin r → ℝ)}

theorem value_add (c d : Coeff k) (x : ℝ) : value (c+d) x = value c x + value d x := by
  simp [value, mul_add, sum_add_distrib]

theorem value_smul (a : ℝ) (c : Coeff k) (x : ℝ) : value (a • c) x = a * value c x := by
  simp [value, mul_sum, mul_left_comm]

def samples (k : ℕ) : Coeff k →ₗ[ℝ] Signal where
  toFun c n := value c n
  map_add' c d := funext fun n => value_add c d n
  map_smul' a c := funext fun n => value_smul a c n

theorem samples_continuous : Continuous (samples k) := by
  change Continuous fun c : Coeff k => fun n : ℕ => value c n
  unfold value
  fun_prop

section
open Polynomial

def vector (k : ℕ) (p : Polynomial ℝ) : Coeff k := fun i => p.coeff i.val

theorem vector_eval {p : Polynomial ℝ} (h : p.natDegree ≤ k) (x : ℝ) :
    value (vector k p) x = p.eval x := by
  rw [eval_eq_sum_range' (Nat.lt_succ_of_le h), ← Fin.sum_univ_eq_sum_range]
  simp [value, vector, mul_comm]

def signalPoly (y : Fin r → ℝ) (A : ℝ) : Coeff (2*r) :=
  vector (2*r) (1 - C A * ∏ i, (X - C (y i))^2)

theorem signal_eval (y : Fin r → ℝ) (A x : ℝ) :
    value (signalPoly y A) x = 1 - A * ∏ i, (x - y i)^2 := by
  unfold signalPoly
  rw [vector_eval]
  · simp [eval_prod]
  · refine (natDegree_sub_le _ _).trans (max_le (by simp) (natDegree_mul_le.trans ?_))
    rw [natDegree_C, zero_add]
    exact (natDegree_prod_le _ _).trans (by simp [natDegree_pow, Nat.mul_comm])

def remainder (r : ℕ) (ε : ℝ) : Coeff (2*r) :=
  vector (2*r) (C (-ε) * (1 + X^(2*r)))

theorem remainder_eval (r : ℕ) (ε x : ℝ) :
    value (remainder r ε) x = -ε * (1 + x^(2*r)) := by
  unfold remainder
  rw [vector_eval]
  · simp
  · apply natDegree_mul_le.trans
    rw [natDegree_C, zero_add]
    exact (natDegree_add_le _ _).trans (by simp)

theorem remainder_top (hr : 0 < r) (ε : ℝ) :
    remainder r ε (Fin.last (2*r)) = -ε := by
  have hn : 2*r ≠ 0 := by omega
  simp [remainder, vector, coeff_C_mul, coeff_X_pow, coeff_one, hn]
end

def raw (O : Set (Fin r → ℝ)) : Set (Coeff (2*r)) :=
  {g | g = 0 ∨ ∃ y η A w, Admissible O y η A ∧ 0 < w ∧ g = (w:ℝ) • signalPoly y A}

def negative (k : ℕ) : Set (Coeff k) :=
  {c | c (Fin.last k) < 0 ∧ ∀ x : ℝ, 0 ≤ x → value c x < 0}

def source (O : Set (Fin r → ℝ)) (δ : ℝ) : Set (Coeff (2*r)) :=
  {c | ‖c‖ < δ ∧ ∃ g ∈ convexHull ℝ (raw O), ∃ b ∈ negative (2*r), c = g + b}

theorem raw_samples : Set.MapsTo (samples (2*r)) (raw O) (generators O) := by
  rintro g (rfl|⟨y,η,A,w,ha,hw,rfl⟩)
  · exact Or.inl (map_zero _)
  · refine Or.inr ⟨y,η,A,w,ha,hw,?_⟩
    rw [map_smul]
    congr 1
    exact funext fun n => signal_eval y A n

theorem source_samples : Set.MapsTo (samples (2*r)) (source O δ) (mixtures O) := by
  have maps : convexHull ℝ (raw O) ⊆ (samples (2*r)) ⁻¹' (convexHull ℝ (generators O)) :=
    convexHull_min (fun _ hg => subset_convexHull ℝ _ (raw_samples hg))
      ((convex_convexHull ℝ _).linear_preimage _)
  rintro c ⟨_,g,hg,b,hb,rfl⟩
  refine ⟨samples _ g, maps hg, fun n => ?_⟩
  change value (g+b) n ≤ value g n
  rw [value_add]
  exact add_le_of_nonpos_right (hb.2 n (by positivity)).le

theorem small (c : Coeff k) (hδ : 0 < δ) : ∃ w : ℝ, 0 < w ∧ ‖w • c‖ < δ := by
  have h : 0 < ‖c‖+1 := by positivity
  let w := δ / (‖c‖+1)
  have hw : 0 < w := div_pos hδ h
  refine ⟨w, hw, ?_⟩
  rw [norm_smul, Real.norm_of_nonneg hw.le]
  exact (mul_lt_mul_of_pos_left (lt_add_one ‖c‖) hw).trans_eq (div_mul_cancel₀ δ h.ne')

theorem realizes (hr : 0 < r) (ho : IsOpen O) (hδ : 0 < δ) (h : gridPoint O) :
    ∃ c ∈ source O δ, ∃ n : Fin r → ℕ, Function.Injective n ∧
      ∀ i, 0 < value c (n i) := by
  obtain ⟨n,hn,η,A,ε,ha,hε,_,hv⟩ := realized ho h
  let y := fun j => (n j:ℝ)
  let g := signalPoly y A
  let b := remainder r ε
  obtain ⟨w,hw,hsmall⟩ := small (g+b) hδ
  have hgen : w • g ∈ raw O := Or.inr ⟨y,η,A,w,ha,hw,rfl⟩
  have hneg : w • b ∈ negative (2*r) := by
    constructor
    · simp only [b, Pi.smul_apply, smul_eq_mul, remainder_top hr]
      exact mul_neg_of_pos_of_neg hw (neg_neg_of_pos hε)
    · intro x hx
      rw [value_smul, remainder_eval]
      exact mul_neg_of_pos_of_neg hw
        (mul_neg_of_neg_of_pos (neg_neg_of_pos hε) (by positivity))
  refine ⟨w • (g+b), ⟨hsmall,_,subset_convexHull ℝ _ hgen,_,hneg,smul_add _ _ _⟩,n,hn,?_⟩
  intro i
  rw [value_smul, value_add, signal_eval, remainder_eval, neg_mul, ← sub_eq_add_neg]
  exact mul_pos hw (hv i)

theorem decoded (hr : 0 < r) {c : Coeff (2*r)} (hc : c ∈ closure (source O δ))
    (n : Fin r → ℕ) (hn : Function.Injective n) (hv : ∀ i, 0 < value c (n i)) :
    gridPoint O :=
  closed_sound (source_samples.closure samples_continuous hc) hr n hn hv

/-- The open set, its closure, and every intermediate choice have the same answer. -/
theorem visit_iff (hr : 0 < r) (ho : IsOpen O) (hδ : 0 < δ) {S : Set (Coeff (2*r))}
    (inner : source O δ ⊆ S) (outer : S ⊆ closure (source O δ)) :
    (∃ c ∈ S, ∃ n : Fin r → ℕ, Function.Injective n ∧ ∀ i, 0 < value c (n i)) ↔
    gridPoint O := by
  constructor
  · rintro ⟨c,hc,n,hn,hv⟩
    exact decoded hr (outer hc) n hn hv
  · intro hg
    obtain ⟨c,hc,v⟩ := realizes hr ho hδ hg
    exact ⟨c,inner hc,v⟩

open Concrete

def initial (c : Coeff 18) := uniform + embedding *ᵥ c

theorem nine_visits {U : Set (Fin 9 → ℝ)} (ho : IsOpen U) (hδ : 0 < δ)
    {S : Set (Coeff 18)} (inner : source U δ ⊆ S) (outer : S ⊆ closure (source U δ)) :
    (∃ μ ∈ initial '' S, ∃ n : Fin 9 → ℕ, Function.Injective n ∧
      ∀ i, 1/20 < (P^(n i) *ᵥ μ) 0) ↔ gridPoint U := by
  rw [← visit_iff (by decide : 0 < 9) ho hδ inner outer]
  constructor
  · rintro ⟨_,⟨c,hc,rfl⟩,n,hn,hv⟩
    exact ⟨c,hc,n,hn,fun i => (threshold_iff c (n i)).mp (hv i)⟩
  · rintro ⟨c,hc,n,hn,hv⟩
    exact ⟨_,⟨c,hc,rfl⟩,n,hn,fun i => (threshold_iff c (n i)).mpr (hv i)⟩

theorem initial_coord (c : Coeff 18) (i : Fin 19) :
    initial c i.castSucc = 1/20 + c i := by
  simp only [initial, uniform, Pi.add_apply, mulVec, dotProduct, embedding, Fin.castSucc_ne_last,
    ite_false, sub_zero]
  simp [ite_mul]

theorem initial_last (c : Coeff 18) :
    initial c (Fin.last 19) = 1/20 - ∑ i, c i := by
  have hl (i : Fin 19) : Fin.last 19 ≠ i.castSucc := (Fin.castSucc_ne_last i).symm
  simp only [initial, uniform, Pi.add_apply, mulVec, dotProduct, embedding, hl, ite_false]
  simp [sum_neg_distrib, sub_eq_add_neg]

theorem total (c : Coeff 18) : ∑ i, initial c i = 1 := by
  rw [Fin.sum_univ_castSucc]
  simp only [initial_coord, initial_last, sum_add_distrib, sum_const, card_univ, Fintype.card_fin,
    nsmul_eq_mul]
  push_cast
  ring

theorem positive {c : Coeff 18} (hc : ‖c‖ ≤ 1/760) (i : Fin 20) : 0 < initial c i := by
  have h (j : Fin 19) : |c j| ≤ 1/760 := (Real.norm_eq_abs _).symm.le.trans
    ((norm_le_pi_norm c j).trans hc)
  induction i using Fin.lastCases with
  | last =>
    have hs := sum_le_sum (s := univ) (fun j _ => (le_abs_self (c j)).trans (h j))
    simp only [sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul] at hs
    rw [initial_last]
    push_cast at hs
    linarith
  | cast i =>
    rw [initial_coord]
    linarith [(abs_le.mp (h i)).1]

theorem bounded : closure (source O δ) ⊆ Metric.closedBall (0:Coeff (2*r)) δ := by
  apply closure_minimal _ Metric.isClosed_closedBall
  exact fun _ hc => by rw [Metric.mem_closedBall, dist_zero_right]; exact hc.1.le

theorem source_compact : IsCompact (closure (source O δ)) :=
  (isCompact_closedBall 0 δ).of_isClosed_subset isClosed_closure bounded

theorem negative_convex : Convex ℝ (negative k) := by
  intro c hc d hd a b ha hb hab
  have hn {x y : ℝ} (hx : x < 0) (hy : y < 0) : a*x + b*y < 0 := by
    rcases ha.eq_or_lt with h|h
    · rw [← h, zero_mul, zero_add]
      exact mul_neg_of_pos_of_neg (by linarith) hy
    · exact add_neg_of_neg_of_nonpos (mul_neg_of_pos_of_neg h hx)
        (mul_nonpos_of_nonneg_of_nonpos hb hy.le)
  refine ⟨hn hc.1 hd.1,fun x hx => ?_⟩
  rw [value_add, value_smul, value_smul]
  exact hn (hc.2 x hx) (hd.2 x hx)

open scoped Pointwise in
theorem source_convex : Convex ℝ (source O δ) := by
  have he : source O δ =
      Metric.ball (0:Coeff (2*r)) δ ∩ (convexHull ℝ (raw O) + negative (2*r)) := by
    ext c
    simp only [source, Set.mem_ofPred, Set.mem_inter_iff, Metric.mem_ball, dist_zero_right,
      Set.mem_add]
    simp [eq_comm]
  rw [he]
  exact (convex_ball _ _).inter ((convex_convexHull ℝ _).add negative_convex)

theorem source_nonempty (hr : 0 < r) (hδ : 0 < δ) : (source O δ).Nonempty := by
  obtain ⟨w,hw,hs⟩ := small (remainder r 1) hδ
  have hz : (0:Coeff (2*r)) ∈ raw O := Or.inl rfl
  refine ⟨_,hs,_,subset_convexHull ℝ _ hz,_,?_,(zero_add _).symm⟩
  constructor
  · simp only [Pi.smul_apply, smul_eq_mul, remainder_top hr]
    exact mul_neg_of_pos_of_neg hw (by norm_num)
  · intro x hx
    rw [value_smul, remainder_eval]
    exact mul_neg_of_pos_of_neg hw (mul_neg_of_neg_of_pos (by norm_num) (by positivity))

theorem initial_continuous : Continuous initial := by
  unfold initial mulVec dotProduct
  fun_prop

theorem image_convex {S : Set (Coeff 18)} (hS : Convex ℝ S) :
    Convex ℝ (initial '' S) := by
  rintro _ ⟨c,hc,rfl⟩ _ ⟨d,hd,rfl⟩ a b ha hb hab
  refine ⟨_,hS hc hd ha hb hab,?_⟩
  unfold initial
  rw [mulVec_add, mulVec_smul, mulVec_smul, smul_add, smul_add, add_add_add_comm,
    ← add_smul, hab, one_smul]

def compactSet (U : Set (Fin 9 → ℝ)) (δ : ℝ) :=
  initial '' closure (source U δ)

theorem compact_properties (U : Set (Fin 9 → ℝ)) (hδ : 0 < δ) (ht : δ ≤ 1/760) :
    (compactSet U δ).Nonempty ∧ IsCompact (compactSet U δ) ∧ Convex ℝ (compactSet U δ) ∧
    ∀ μ ∈ compactSet U δ, (∑ i, μ i) = 1 ∧ ∀ i, 0 < μ i := by
  refine ⟨((source_nonempty (by decide : 0 < 9) hδ).mono subset_closure).image _,
    (source_compact (O := U) (δ := δ)).image initial_continuous,
    image_convex (source_convex (O := U) (δ := δ)).closure,?_⟩
  rintro _ ⟨c,hc,rfl⟩
  have h := bounded hc
  rw [Metric.mem_closedBall, dist_zero_right] at h
  exact ⟨total c, positive (h.trans ht)⟩

theorem compact_visits {U : Set (Fin 9 → ℝ)} (ho : IsOpen U) (hδ : 0 < δ) :
    (∃ μ ∈ compactSet U δ, ∃ n : Fin 9 → ℕ, Function.Injective n ∧
      ∀ i, 1/20 < (P^(n i) *ᵥ μ) 0) ↔ gridPoint U :=
  nine_visits ho hδ subset_closure (Set.Subset.refl _)

end
end Thresholds.Body
