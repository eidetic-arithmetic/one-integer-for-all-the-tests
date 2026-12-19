import Mathlib

/-!
The loss argument for arbitrary real mixtures and their pointwise limits.
Each coordinate of a signal is its value on one nonnegative integer day.
-/

namespace Thresholds.ConvexWindows
open Finset

noncomputable section
variable {r : ℕ} {O : Set (Fin r → ℝ)} {y : Fin r → ℝ} {η A : ℝ}

def window (y : Fin r → ℝ) (A : ℝ) (n : ℕ) :=
  1 - A * ∏ i, ((n:ℝ) - y i)^2

structure Admissible (O : Set (Fin r → ℝ)) (y : Fin r → ℝ) (η A : ℝ) : Prop where
  radius : 0 < η
  small : η < 1/4
  amplitude : 0 < A
  loss : (r:ℝ) + 1 < A * η^(2*r)
  box : ∀ x : Fin r → ℝ, (∀ i, |x i - y i| ≤ η) → x ∈ O

def gridPoint (O : Set (Fin r → ℝ)) :=
  ∃ z : Fin r → ℕ, Function.Injective z ∧ (fun i => (z i:ℝ)) ∈ O

theorem Admissible.capped (h : Admissible O y η A) (n : ℕ) : window y A n ≤ 1 := by
  have ht := h.amplitude
  exact sub_le_self _ (by positivity)

theorem Admissible.miss (h : Admissible O y η A) (n : ℕ)
    (hn : ∀ j, η ≤ |(n:ℝ)-y j|) : window y A n < -(r:ℝ) := by
  have hp : ∏ _i : Fin r, η ^ 2 ≤ ∏ j, ((n:ℝ) - y j)^2 := by
    refine prod_le_prod₀ (fun _ _ => sq_nonneg _) fun j _ => ?_
    simpa using pow_le_pow_left₀ h.radius.le (hn j) 2
  rw [prod_const, card_univ, Fintype.card_fin, ← pow_mul] at hp
  unfold window
  linarith only [h.loss, mul_le_mul_of_nonneg_left hp h.amplitude.le]

theorem Admissible.decode (h : Admissible O y η A) (times : Fin r → ℕ)
    (ht : Function.Injective times) (hg : 0 < ∑ i, window y A (times i)) :
    gridPoint O := by
  have hit (i : Fin r) : ∃ j, |(times i:ℝ) - y j| < η := by
    by_contra! hm
    have hmiss := h.miss _ hm
    have cap := sum_le_sum (s := univ.erase i) (fun j _ => h.capped (times j))
    rw [sum_const, nsmul_eq_mul, mul_one] at cap
    have hc : ((univ.erase i).card:ℝ) ≤ r := by
      exact_mod_cast ((card_le_univ (univ.erase i)).trans_eq (Fintype.card_fin r))
    have he := sum_erase_add univ (fun j => window y A (times j)) (mem_univ i)
    linarith only [cap,hc,hmiss,he,hg]
  choose slot hs using hit
  have hj : Function.Injective slot := by
    intro i j e
    have hi := abs_lt.mp (hs i)
    have hj := abs_lt.mp (hs j)
    rw [e] at hi
    apply ht
    have h1 : (times i:ℝ) < times j + 1 := by linarith [h.small]
    have h2 : (times j:ℝ) < times i + 1 := by linarith [h.small]
    have e1 : times i < times j + 1 := by exact_mod_cast h1
    have e2 : times j < times i + 1 := by exact_mod_cast h2
    omega
  choose src hsrc using Finite.surjective_of_injective hj
  have hin : Function.Injective src := Function.LeftInverse.injective hsrc
  refine ⟨fun j => times (src j), ht.comp hin, h.box _ fun j => ?_⟩
  have hm := hs (src j)
  rw [hsrc j] at hm
  exact hm.le

abbrev Signal := ℕ → ℝ

def generators (O : Set (Fin r → ℝ)) : Set Signal :=
  {g | g = 0 ∨ ∃ y η A w, Admissible O y η A ∧ 0 < w ∧ g = (w:ℝ) • window y A}

/-- This larger signal class allows arbitrary nonpositive remainders.
The coefficient construction in the paper requires a strictly negative
polynomial remainder, so inclusion of its integer samples suffices. -/
def mixtures (O : Set (Fin r → ℝ)) : Set Signal :=
  {q | ∃ g ∈ convexHull ℝ (generators O), ∀ t, q t ≤ g t}

theorem closed_sound {q : Signal} (hq : q ∈ closure (mixtures O)) (hr : 0 < r)
    (times : Fin r → ℕ) (ht : Function.Injective times)
    (hv : ∀ i, 0 < q (times i)) : gridPoint O := by
  by_contra hn
  let half : Set Signal := {g | (∑ i, g (times i)) ≤ 0}
  have ch : Convex ℝ half := by
    intro f hf g hg a b ha hb _
    change (∑ i, (a • f + b • g) (times i)) ≤ 0
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, sum_add_distrib, ← mul_sum]
    exact add_nonpos (mul_nonpos_of_nonneg_of_nonpos ha hf)
      (mul_nonpos_of_nonneg_of_nonpos hb hg)
  have closed : IsClosed half := isClosed_le (by fun_prop) continuous_const
  have hgen : generators O ⊆ half := by
    rintro g (rfl|⟨y,η,A,w,ha,hw,rfl⟩)
    · show (∑ i, (0:Signal) (times i)) ≤ 0
      simp
    · have hs : (∑ i, window y A (times i)) ≤ 0 :=
        le_of_not_gt fun h => hn (ha.decode times ht h)
      change (∑ i, (w • window y A) (times i)) ≤ 0
      simp only [Pi.smul_apply, smul_eq_mul, ← mul_sum]
      exact mul_nonpos_of_nonneg_of_nonpos hw.le hs
  have hmix : mixtures O ⊆ half := by
    rintro g ⟨u,hu,le⟩
    exact (sum_le_sum (s := univ) fun i _ => le (times i)).trans
      (convexHull_min hgen ch hu)
  have hq' : (∑ i, q (times i)) ≤ 0 := closure_minimal hmix closed hq
  let i : Fin r := ⟨0,hr⟩
  exact (not_lt_of_ge hq') (sum_pos (fun j _ => hv j) ⟨i,mem_univ i⟩)

theorem window_center (times : Fin r → ℕ) (A : ℝ) (i : Fin r) :
    window (fun j => (times j:ℝ)) A (times i) = 1 := by
  unfold window
  rw [prod_eq_zero (mem_univ i) (by simp)]
  simp

theorem admissible_of_open (ho : IsOpen O) (hy : y ∈ O) :
    ∃ η A, Admissible O y η A := by
  obtain ⟨ε,hε,hs⟩ := Metric.isOpen_iff.mp ho y hy
  let δ := min (ε/2) (1/8)
  have hd : 0 < δ := by unfold δ; positivity
  have hde : δ < ε := lt_of_le_of_lt (min_le_left _ _) (by linarith)
  have hq : δ < 1/4 := lt_of_le_of_lt (min_le_right _ _) (by norm_num)
  refine ⟨δ, ((r:ℝ)+2)/δ^(2*r), hd, hq, by positivity, ?_, ?_⟩
  · rw [div_mul_cancel₀ _ (by positivity)]
    linarith
  · intro z hz
    apply hs
    rw [Metric.mem_ball, dist_pi_lt_iff hε]
    exact fun i => by rw [Real.dist_eq]; exact (hz i).trans_lt hde

/-- At integer centers in the open box one may add a strictly negative
polynomial of full degree while preserving every prescribed positive sign. -/
theorem realized (ho : IsOpen O) (hg : gridPoint O) :
    ∃ times : Fin r → ℕ, Function.Injective times ∧
    ∃ η A ε : ℝ, Admissible O (fun j => (times j:ℝ)) η A ∧ 0 < ε ∧
      let g := window (fun j => (times j:ℝ)) A
      let q := fun t : ℕ => g t - ε*(1+(t:ℝ)^(2*r))
      q ∈ mixtures O ∧ ∀ i, 0 < q (times i) := by
  obtain ⟨n,hn,hO⟩ := hg
  obtain ⟨η,A,ha⟩ := admissible_of_open ho hO
  let B : ℝ := 2 + ∑ i, (n i:ℝ)^(2*r)
  have hp : 0 < B := by unfold B; positivity
  let g := window (fun j => (n j:ℝ)) A
  have mem : g ∈ generators O := Or.inr
    ⟨_,η,A,1,ha,by norm_num,by rw [one_smul]⟩
  refine ⟨n,hn,η,A,B⁻¹,ha,by positivity,?_,?_⟩
  · exact ⟨g,subset_convexHull ℝ _ mem, fun _ => sub_le_self _ (by positivity)⟩
  · intro i
    have ht : 1+(n i:ℝ)^(2*r) < B := by
      have t := single_le_sum (f := fun i => (n i:ℝ)^(2*r))
        (fun _ _ => by positivity) (mem_univ i)
      unfold B
      linarith
    dsimp
    rw [window_center, sub_pos, inv_mul_lt_iff₀ hp, mul_one]
    exact ht

theorem closed_iff (ho : IsOpen O) (hr : 0 < r) :
    (∃ q ∈ closure (mixtures O), ∃ n : Fin r → ℕ, Function.Injective n ∧
      ∀ i, 0 < q (n i)) ↔ gridPoint O := by
  constructor
  · rintro ⟨q,hq,n,hn,hv⟩
    exact closed_sound hq hr n hn hv
  · intro hg
    obtain ⟨n,hn,η,A,ε,_,_,hq,hv⟩ := realized ho hg
    exact ⟨_,subset_closure hq,n,hn,hv⟩

end
end Thresholds.ConvexWindows
