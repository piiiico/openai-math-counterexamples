/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: MIT.
OpenAI Codex assisted with the Lean proof.
-/
import CappedValue
import FactorBound

namespace Family088

theorem simplexWeight_eq_weight (d : ℕ) (hd : 2 ≤ d) :
    simplexWeight d = Family088FactorBound.weight d := by
  simp [simplexWeight, Family088FactorBound.weight, hd]

theorem simplexWeight_pos (d : ℕ) (hd : 2 ≤ d) : 0 < simplexWeight d := by
  rw [simplexWeight_eq_weight d hd]
  exact Family088FactorBound.weight_pos d (by omega)

theorem simplexWeight_split (d : ℕ) (hd : 20 ≤ d) :
    simplexWeight d < simplexWeight (d / 2) * simplexWeight (d - d / 2) := by
  rw [simplexWeight_eq_weight d (by omega), simplexWeight_eq_weight (d / 2) (by omega),
    simplexWeight_eq_weight (d - d / 2) (by omega)]
  exact Family088FactorBound.weight_split d hd

private theorem zero_le_foldMax (xs : List ℚ) : 0 ≤ xs.foldr max 0 := by
  induction xs with
  | nil => exact le_rfl
  | cons x xs ih => exact ih.trans (le_max_right x _)

private theorem le_foldMax {x : ℚ} {xs : List ℚ} (hx : x ∈ xs) : x ≤ xs.foldr max 0 := by
  induction xs with
  | nil => simp at hx
  | cons a xs ih =>
    rcases List.mem_cons.mp hx with rfl | hm
    · exact le_max_left _ _
    · exact (ih hm).trans (le_max_right _ _)

private theorem foldMax_mem {xs : List ℚ} (h : 0 < xs.foldr max 0) :
    xs.foldr max 0 ∈ xs := by
  induction xs with
  | nil => simp at h
  | cons x xs ih =>
    change 0 < max x (xs.foldr max 0) at h
    change max x (xs.foldr max 0) ∈ x :: xs
    rcases le_total x (xs.foldr max 0) with hl | hr
    · rw [max_eq_right hl] at h ⊢
      exact List.mem_cons_of_mem _ (ih h)
    · rw [max_eq_left hr]
      exact List.mem_cons_self ..

theorem cappedValue_nonneg (n : ℕ) : 0 ≤ cappedValue n := by
  by_cases hn : 2 ≤ n
  · rw [cappedValue_recurrence n hn]
    exact zero_le_foldMax _
  · interval_cases n
    · simp [cappedValue_zero]
    · simp [cappedValue_one]

private theorem le_cappedValue_small {d n : ℕ} (hd : 2 ≤ d) (hcap : d ≤ 19) (hdn : d ≤ n) :
    simplexWeight d * cappedValue (n - d) ≤ cappedValue n := by
  rw [cappedValue_recurrence n (hd.trans hdn), boundedStep]
  apply le_foldMax
  apply List.mem_map.mpr
  refine ⟨d - 1, List.mem_range.mpr (by omega), ?_⟩
  have he : d - 1 + 1 = d := by omega
  rw [he, if_pos hdn]

private theorem cappedValue_pos {n : ℕ} (hn : 2 ≤ n) : 0 < cappedValue n := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    by_cases hn4 : 4 ≤ n
    · have h2 := simplexWeight_pos 2 (le_refl _)
      exact (mul_pos h2 (ih (n - 2) (by omega) (by omega))).trans_le
        (le_cappedValue_small (by decide : 2 ≤ 2) (by decide) (by omega))
    · have h := le_cappedValue_small hn (by omega : n ≤ 19) (le_refl n)
      rw [Nat.sub_self, cappedValue_zero, mul_one] at h
      exact (simplexWeight_pos n hn).trans_le h

/-- Every admissible factor is allowed in this inequality even though the
defining recurrence uses only factors through dimension nineteen. -/
theorem weight_mul_cappedValue_le (d n : ℕ) (hd : 2 ≤ d) (hdn : d ≤ n) :
    simplexWeight d * cappedValue (n - d) ≤ cappedValue n := by
  induction d using Nat.strong_induction_on generalizing n with
  | h d ih =>
    by_cases hcap : d ≤ 19
    · exact le_cappedValue_small hd hcap hdn
    · let a := d / 2
      let b := d - a
      have hlarge : 20 ≤ d := by omega
      have ha : 2 ≤ a := by dsimp [a]; omega
      have hb : 2 ≤ b := by dsimp [a, b]; omega
      have han : a ≤ n := by dsimp [a]; omega
      have hbn : b ≤ n - a := by dsimp [a, b]; omega
      have hal : a < d := by dsimp [a]; omega
      have hbl : b < d := by dsimp [a, b]; omega
      have hsub : n - a - b = n - d := by dsimp [a, b]; omega
      calc
        _ ≤ (simplexWeight a * simplexWeight b) * cappedValue (n - d) :=
          mul_le_mul_of_nonneg_right (simplexWeight_split d hlarge).le (cappedValue_nonneg _)
        _ = simplexWeight a * (simplexWeight b * cappedValue (n - a - b)) := by rw [hsub, mul_assoc]
        _ ≤ simplexWeight a * cappedValue (n - a) :=
          mul_le_mul_of_nonneg_left (ih b hbl (n - a) hb hbn) (simplexWeight_pos a ha).le
        _ ≤ _ := ih a hal n ha han

theorem admissible_product_le (parts : List ℕ) (hp : ∀ d ∈ parts, 2 ≤ d) :
    (parts.map simplexWeight).prod ≤ cappedValue parts.sum := by
  induction parts with
  | nil => simp [cappedValue_zero]
  | cons d parts ih =>
    have hd := hp d (List.mem_cons_self ..)
    have hs := ih (fun e he => hp e (List.mem_cons_of_mem _ he))
    simp only [List.map_cons, List.prod_cons, List.sum_cons]
    calc
      _ ≤ simplexWeight d * cappedValue parts.sum :=
        mul_le_mul_of_nonneg_left hs (simplexWeight_pos d hd).le
      _ ≤ _ := by
        simpa only [Nat.add_sub_cancel_left] using
          weight_mul_cappedValue_le d (d + parts.sum) hd (Nat.le_add_right ..)

/-- The cap19 maximum has an admissible witness of each size other than one. -/
theorem cappedValue_attained (n : ℕ) (hn : n ≠ 1) :
    ∃ parts : List ℕ, parts.sum = n ∧ (∀ d ∈ parts, 2 ≤ d) ∧
      (parts.map simplexWeight).prod = cappedValue n := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    by_cases hzero : n = 0
    · subst n
      exact ⟨[], rfl, by simp, by simp [cappedValue_zero]⟩
    · have hn2 : 2 ≤ n := by omega
      have hpos := cappedValue_pos hn2
      have hrec := cappedValue_recurrence n hn2
      unfold boundedStep at hrec
      have hmem := foldMax_mem (hrec ▸ hpos)
      rw [← hrec] at hmem
      obtain ⟨j, _, hterm⟩ := List.mem_map.mp hmem
      have hjn : j + 1 ≤ n := by
        by_contra h
        simp only [if_neg h] at hterm
        rw [← hterm] at hpos
        exact lt_irrefl 0 hpos
      rw [if_pos hjn] at hterm
      have hd : 2 ≤ j + 1 := by
        by_contra h
        have hz : j = 0 := by omega
        subst j
        rw [← hterm] at hpos
        simp [simplexWeight] at hpos
      have hn1 : n - (j + 1) ≠ 1 := by
        intro he
        rw [he, cappedValue_one, mul_zero] at hterm
        exact hpos.ne' hterm.symm
      obtain ⟨parts, hsum, hall, hval⟩ := ih (n - (j + 1)) (by omega) hn1
      refine ⟨(j + 1) :: parts, ?_, ?_, ?_⟩
      · simp only [List.sum_cons, hsum]
        omega
      · intro x hx
        rcases List.mem_cons.mp hx with rfl | h
        · exact hd
        · exact hall x h
      · simpa only [List.map_cons, List.prod_cons, hval] using hterm

def admissibleProducts (n : ℕ) : Set ℚ :=
  {v | ∃ parts : List ℕ, parts.sum = n ∧ (∀ d ∈ parts, 2 ≤ d) ∧
    (parts.map simplexWeight).prod = v}

/-- The capped recurrence computes the maximum over all admissible
simplex products, with no cap on the parts in the set being maximized. -/
theorem cappedValue_greatest (n : ℕ) (hn : n ≠ 1) :
    IsGreatest (admissibleProducts n) (cappedValue n) := by
  refine ⟨cappedValue_attained n hn, ?_⟩
  rintro x ⟨parts, rfl, hparts, rfl⟩
  exact admissible_product_le parts hparts

/-- The multiplicative period applies to the unrestricted product maxima. -/
theorem unrestricted_product_periodicity (n : ℕ) (hn : 100 ≤ n) :
    IsGreatest (admissibleProducts (n + 13)) (simplexWeight 13 * cappedValue n) := by
  rw [← cappedValue_periodicity n hn]
  exact cappedValue_greatest _ (by omega)

#print axioms simplexWeight_split
#print axioms cappedValue_greatest
#print axioms unrestricted_product_periodicity
end Family088
