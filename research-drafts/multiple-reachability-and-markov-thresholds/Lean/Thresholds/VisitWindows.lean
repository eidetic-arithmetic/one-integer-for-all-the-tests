import Std

namespace Thresholds.VisitWindows

/-- Integral samples see exactly one negative value of this quadratic. -/
def gate (n r : Int) := (4*(n-r))*(4*(n-r))-1

theorem center (n : Int) : gate n n = -1 := by simp [gate]

theorem away {n r : Int} (h : n ≠ r) : 0 < gate n r := by
  unfold gate
  by_cases smaller : n < r
  · have hn : 4*(n-r) < -1 := by omega
    have hsq := Int.mul_le_mul_of_nonpos_right (show 4*(n-r) ≤ -2 by omega)
      (show 4*(n-r) ≤ 0 by omega)
    omega
  · have hp : 2 ≤ 4*(n-r) := by omega
    have hsq := Int.mul_le_mul_of_nonneg_right hp (show 0 ≤ 4*(n-r) by omega)
    omega

def gates (n : Int) : List Int → Int
  | [] => 1
  | a::as => gate n a * gates n as

theorem outside_positive (n : Int) (rs : List Int) (h : n ∉ rs) : 0 < gates n rs := by
  induction rs with
  | nil => simp [gates]
  | cons r rs ih =>
    simp only [List.mem_cons, not_or] at h
    exact Int.mul_pos (away h.1) (ih h.2)

theorem inside_negative (n : Int) (rs : List Int) (unique : rs.Nodup)
    (h : n ∈ rs) : gates n rs < 0 := by
  induction rs with
  | nil => simp at h
  | cons r rs ih =>
    obtain ⟨absent,tail⟩ := List.nodup_cons.mp unique
    rcases List.mem_cons.mp h with e | htail
    · subst r
      simp only [gates, center, Int.neg_one_mul]
      have := outside_positive n rs absent
      omega
    · have ne : n ≠ r := by intro eq; subst r; exact absent htail
      exact Int.mul_neg_of_pos_of_neg (away ne) (ih tail htail)

theorem exact_integer_visits (n : Int) (rs : List Int) (unique : rs.Nodup) :
    0 < -(gates n rs) ↔ n ∈ rs := by
  constructor
  · intro h
    by_cases member : n ∈ rs
    · exact member
    · have := outside_positive n rs member
      omega
  · intro h
    have := inside_negative n rs unique h
    omega

/-- Taking the full quota in several disjoint windows saturates each count. -/
theorem quota_saturation (unused : List Nat) (total : unused.sum = 0) :
    ∀ d ∈ unused, d = 0 := by
  induction unused with
  | nil => simp
  | cons first rest ih =>
    simp only [List.sum_cons] at total
    intro d member
    rcases List.mem_cons.mp member with e | h
    · omega
    · exact ih (by omega) d h

theorem cubic_realization (t : Int) :
    (t*t-22*t-50)*(t-11)-810 = (t-2)*(t-5)*(t-26) := by grind

theorem cubic_hits (t : Int) :
    (t*t-22*t-50)*(t-11)-810 = 0 ↔ t = 2 ∨ t = 5 ∨ t = 26 := by
  rw [cubic_realization]
  simp only [Int.mul_eq_zero]
  omega

/-- A single loss below minus the visit count dominates all unit-capped gains. -/
theorem capped_sum (xs : List Rat) (h : ∀ x ∈ xs, x ≤ 1) :
    xs.sum ≤ (xs.length : Rat) := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have hc := h x (by simp)
    have ht := ih (fun a ha => h a (by simp [ha]))
    simp only [List.sum_cons, List.length_cons]
    grind

theorem missed_window (bad : Rat) (rest : List Rat) (h : ∀ x ∈ rest, x ≤ 1)
    (miss : bad < -((rest.length : Rat) + 1)) : bad + rest.sum < 0 := by
  have bound := capped_sum rest h
  grind

/-- If a finite mixture of weighted scores is strictly positive, some term is positive. -/
theorem positive_term (xs : List Rat) (h : 0 < xs.sum) : ∃ x ∈ xs, 0 < x := by
  induction xs with
  | nil => simp at h
  | cons x xs ih =>
    simp only [List.sum_cons] at h
    by_cases hp : 0 < x
    · exact ⟨x, by simp, hp⟩
    · obtain ⟨y,hy,pos⟩ := ih (by grind)
      exact ⟨y,by simp [hy],pos⟩

end Thresholds.VisitWindows
