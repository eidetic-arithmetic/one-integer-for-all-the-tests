import Thresholds.Inverse

/-!
A deterministic choice of distinct times for the nine-variable instance.
Nonmaximal coordinates use different residues modulo nine. The largest
time stays far enough away to force the sign needed by the quadric.
-/

namespace Thresholds.Labels
open Finset Inverse
noncomputable section

abbrev Index := Fin 9
abbrev Slopes := Index → Fin 3
abbrev Offsets := Index → Fin 721

def slope (b : Fin 3) : ℕ := if b = 0 then 0 else if b = 1 then 1 else 36

def smallTime (u : Index → ℕ) (i : Index) : ℕ :=
  if u i ≤ 720 then i.val + 1 else 9 * (u i / 324 - 1) + i.val + 1

theorem small_injective (u : Index → ℕ) : Function.Injective (smallTime u) := by
  intro i j he
  apply Fin.ext
  unfold smallTime at he
  split_ifs at he <;> omega

def time (u : Index → ℕ) (a i : Index) :=
  if i = a then (if u a ≤ 720 then 324 else u a) else smallTime u i

theorem positive (u : Index → ℕ) (a i : Index) : 0 < time u a i := by
  unfold time smallTime
  split_ifs <;> omega

theorem dominant {u : Index → ℕ} {a : Index} (hm : ∀ i, u i ≤ u a)
    {i : Index} (hi : i ≠ a) : 9 * time u a i < time u a a := by
  have h := hm i
  rw [time, ite_eq_right hi, time, ite_eq_left rfl]
  unfold smallTime
  split_ifs <;> omega

theorem distinct {u : Index → ℕ} {a : Index} (hm : ∀ i, u i ≤ u a) :
    Function.Injective (time u a) := by
  intro i j hij
  by_cases hi : i = a
  · subst i
    by_contra h
    have hlt := dominant hm (Ne.symm h)
    omega
  by_cases hj : j = a
  · subst j
    have hlt := dominant hm hi
    omega
  rw [time,ite_eq_right hi,time,ite_eq_right hj] at hij
  exact small_injective u hij

theorem represent (u : Index → ℕ) (a i : Index) :
    ∃ b : Fin 3, ∃ c : Fin 721, slope b * time u a i + c.val = u i := by
  by_cases h : u i ≤ 720
  · exact ⟨0,⟨u i,by omega⟩,by simp [slope]⟩
  by_cases hi : i = a
  · subst i
    exact ⟨1,0,by simp [slope,time,h]⟩
  have e : time u a i = 9 * (u i / 324 - 1) + i.val + 1 := by
    simp [time,smallTime,hi,h]
  refine ⟨2,⟨u i - 36 * time u a i, by omega⟩,?_⟩
  change 36 * time u a i + (u i - 36 * time u a i) = u i
  omega

theorem center_negative (v : Index → ℕ) (a : Index) (hd : ∀ i, i ≠ a → 9 * v i < v a) :
    let z := fun i => (v i:ℝ)
    (rootsPoly z).eval (center z) < 0 := by
  let z := fun i => (v i:ℝ)
  have hlt (i : Index) (hi : i ≠ a) : 9 * z i < z a := by
    unfold z
    exact_mod_cast hd i hi
  have hcenter : ∑ i, z i = 9 * center z := by
    norm_num [sum_center z]
  have hl : z a ≤ ∑ i, z i :=
    single_le_sum (f := z) (fun _ _ => Nat.cast_nonneg _) (mem_univ a)
  have hm (i : Index) (hi : i ≠ a) : z i < z a := by
    have hn : 0 ≤ z i := Nat.cast_nonneg _
    linarith [hlt i hi]
  obtain ⟨b,hb,hba⟩ := exists_mem_ne (s := (univ:Finset Index)) (by decide) a
  have hu := sum_lt_sum (s := univ) (f := z) (g := fun _ => z a)
    (fun i _ => if h : i = a then by rw [h] else (hm i h).le) ⟨b,hb,hm b hba⟩
  simp only [sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul] at hu
  norm_num [Index] at hu
  change (rootsPoly z).eval (center z) < 0
  rw [roots_eval, ← prod_erase_mul _ _ (mem_univ a)]
  apply mul_neg_of_pos_of_neg _ (by linarith)
  apply prod_pos
  intro i hi
  linarith [hlt i (mem_erase.mp hi).1]

theorem finite_relabelling (u : Index → ℕ) :
    ∃ n : Index → ℕ, (∀ i, 0 < n i) ∧ Function.Injective n ∧
      (rootsPoly (fun i => (n i:ℝ))).eval (center (fun i => (n i:ℝ))) < 0 ∧
      ∃ b : Slopes, ∃ c : Offsets, ∀ i, slope (b i) * n i + (c i).val = u i := by
  obtain ⟨a,_,hm⟩ := exists_max_image univ u univ_nonempty
  have h (i : Index) := hm i (mem_univ i)
  choose b c hc using represent u a
  exact ⟨time u a,positive u a,distinct h,center_negative _ a (fun _ => dominant h),b,c,hc⟩

end
end Thresholds.Labels
