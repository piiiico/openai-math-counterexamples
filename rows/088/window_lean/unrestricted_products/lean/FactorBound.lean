/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: MIT.
OpenAI Codex assisted with the Lean proof.
-/
import Mathlib

namespace Family088FactorBound

def weight (n : ℕ) : ℚ := ((n : ℚ) + 1) * (n : ℚ) ^ n / (n.factorial : ℚ)

theorem weight_pos (n : ℕ) (hn : 0 < n) : 0 < weight n := by
  have h : (0 : ℚ) < n := by exact_mod_cast hn
  have hf : (0 : ℚ) < n.factorial := by exact_mod_cast Nat.factorial_pos n
  unfold weight
  positivity

def rho (n : ℕ) : ℚ :=
  (((n : ℚ) + 2) / ((n : ℚ) + 1)) * ((((n : ℚ) + 1) / (n : ℚ)) ^ n)

theorem rho_pos (n : ℕ) (hn : 0 < n) : 0 < rho n := by
  have h : (0 : ℚ) < n := by exact_mod_cast hn
  unfold rho
  positivity

theorem weight_succ (n : ℕ) (hn : 0 < n) : weight (n + 1) = weight n * rho n := by
  have h : (0 : ℚ) < n := by exact_mod_cast hn
  have hf : (0 : ℚ) < n.factorial := by exact_mod_cast Nat.factorial_pos n
  simp only [weight, rho, Nat.factorial_succ, Nat.cast_mul, Nat.cast_add, Nat.cast_one,
    div_pow, pow_succ]
  field_simp
  ring

def evenRatio (m : ℕ) : ℚ :=
  ((m : ℚ) + 1) ^ 2 * ((2 * m).factorial : ℚ) /
    ((2 * (m : ℚ) + 1) * 4 ^ m * (m.factorial : ℚ) ^ 2)

theorem evenRatio_pos (m : ℕ) : 0 < evenRatio m := by
  have hf (n : ℕ) : (0 : ℚ) < n.factorial := by exact_mod_cast Nat.factorial_pos n
  unfold evenRatio
  positivity

theorem evenRatio_weight (m : ℕ) (hm : 0 < m) :
    weight m ^ 2 / weight (2 * m) = evenRatio m := by
  have h : (0 : ℚ) < m := by exact_mod_cast hm
  have hf (n : ℕ) : (0 : ℚ) < n.factorial := by exact_mod_cast Nat.factorial_pos n
  simp only [weight, evenRatio, Nat.cast_mul, Nat.cast_ofNat]
  have hp : (2 * (m : ℚ)) ^ (2 * m) = 4 ^ m * ((m : ℚ) ^ m) ^ 2 := by
    calc
      _ = ((2 * (m : ℚ)) ^ 2) ^ m := by rw [pow_mul]
      _ = (4 * (m : ℚ) ^ 2) ^ m := by norm_num [mul_pow]
      _ = _ := by rw [mul_pow, ← pow_mul, Nat.mul_comm 2 m, pow_mul]
  rw [hp]
  field_simp

theorem evenRatio_step (m : ℕ) :
    evenRatio (m + 1) = evenRatio m *
      (((m : ℚ) + 2) ^ 2 * (2 * (m : ℚ) + 1) ^ 2 /
        (2 * (2 * (m : ℚ) + 3) * ((m : ℚ) + 1) ^ 3)) := by
  have hf (n : ℕ) : (0 : ℚ) < n.factorial := by exact_mod_cast Nat.factorial_pos n
  have hfact : (2 * (m + 1)).factorial = (2 * m + 2) * (2 * m + 1) * (2 * m).factorial := by
    rw [show 2 * (m + 1) = (2 * m + 1) + 1 by omega, Nat.factorial_succ, Nat.factorial_succ]
    ring
  unfold evenRatio
  rw [hfact]
  simp only [Nat.factorial_succ, Nat.cast_mul, Nat.cast_add, Nat.cast_one, Nat.cast_ofNat, pow_succ]
  field_simp
  ring

theorem evenRatio_lt_succ (m : ℕ) (hm : 1 ≤ m) : evenRatio m < evenRatio (m + 1) := by
  rw [evenRatio_step]
  conv_lhs => rw [← mul_one (evenRatio m)]
  apply mul_lt_mul_of_pos_left _ (evenRatio_pos m)
  have hm' : (1 : ℚ) ≤ m := by exact_mod_cast hm
  apply (one_lt_div (by positivity)).mpr
  have polynomial : 0 < 2 * ((m : ℚ) - 1) ^ 3 + 9 * ((m : ℚ) - 1) ^ 2 +
      10 * ((m : ℚ) - 1) + 1 := by have := sub_nonneg.mpr hm'; positivity
  nlinarith only [polynomial]

theorem evenRatio_gt_one (m : ℕ) (hm : 10 ≤ m) : 1 < evenRatio m := by
  induction m, hm using Nat.le_induction with
  | base => norm_num [evenRatio, Nat.factorial]
  | succ n hn ih => exact ih.trans (evenRatio_lt_succ n (by omega))

theorem weight_even_split (m : ℕ) (hm : 10 ≤ m) :
    weight (2 * m) < weight m * weight m := by
  have h := evenRatio_gt_one m hm
  rw [← evenRatio_weight m (by omega)] at h
  have hpos := weight_pos (2 * m) (by omega)
  exact (one_lt_div hpos).mp h |>.trans_eq (pow_two _)

private theorem rho_double_formula (m : ℕ) (hm : 0 < m) :
    rho m / rho (2 * m) =
      (((m : ℚ) + 2) * (2 * (m : ℚ) + 1) / (2 * ((m : ℚ) + 1) ^ 2)) *
        (1 - 1 / (2 * (m : ℚ) + 1) ^ 2) ^ m := by
  have h : (0 : ℚ) < m := by exact_mod_cast hm
  have hunit :
      (((m : ℚ) + 1) / (m : ℚ)) / (((2 * (m : ℚ) + 1) / (2 * (m : ℚ))) ^ 2) =
        1 - 1 / (2 * (m : ℚ) + 1) ^ 2 := by
    field_simp
    ring
  have hpower :
      (((m : ℚ) + 1) / (m : ℚ)) ^ m / (((2 * (m : ℚ) + 1) / (2 * (m : ℚ))) ^ (2 * m)) =
        (1 - 1 / (2 * (m : ℚ) + 1) ^ 2) ^ m := by
    rw [pow_mul, ← div_pow, hunit]
  have hfactor :
      (((m : ℚ) + 2) / ((m : ℚ) + 1)) / ((2 * (m : ℚ) + 2) / (2 * (m : ℚ) + 1)) =
        ((m : ℚ) + 2) * (2 * (m : ℚ) + 1) / (2 * ((m : ℚ) + 1) ^ 2) := by
    field_simp
  simp only [rho, Nat.cast_mul, Nat.cast_ofNat]
  rw [mul_div_mul_comm, hfactor, hpower]

/-- The doubled-index comparison suffices for the odd split. A single
Bernoulli inequality proves it over the rationals. -/
theorem rho_double_lt (m : ℕ) (hm : 2 ≤ m) : rho (2 * m) < rho m := by
  have hm0 : 0 < m := by omega
  apply (one_lt_div (rho_pos _ (by omega))).mp
  rw [rho_double_formula m hm0]
  let x : ℚ := m
  have hx : 2 ≤ x := by change (2 : ℚ) ≤ (m : ℚ); exact_mod_cast hm
  have hx0 : 0 < x := by linarith
  have hx1 : 0 < x - 1 := by linarith
  have hsmall : 1 ≤ (2 * x + 1) ^ 2 := by nlinarith only [hx, sq_nonneg x]
  have hdiv : 1 / (2 * x + 1) ^ 2 ≤ 1 := (div_le_one (by positivity)).mpr hsmall
  have hneg : (-2 : ℚ) ≤ -(1 / (2 * x + 1) ^ 2) := by linarith
  have hbern : 1 - x / (2 * x + 1) ^ 2 ≤ (1 - 1 / (2 * x + 1) ^ 2) ^ m := by
    calc
      _ = 1 + x * -(1 / (2 * x + 1) ^ 2) := by ring
      _ ≤ _ := by simpa only [sub_eq_add_neg] using one_add_mul_le_pow hneg m
  let a : ℚ := (x + 2) * (2 * x + 1) / (2 * (x + 1) ^ 2)
  have ha : 0 < a := by dsimp [a]; positivity
  change 1 < a * (1 - 1 / (2 * x + 1) ^ 2) ^ m
  have hp : 0 < x * (2 * x + 1) * (x - 1) := by positivity
  have hstrict : 1 < a * (1 - x / (2 * x + 1) ^ 2) := by
    dsimp [a]
    field_simp (disch := positivity)
    nlinarith only [hp]
  exact hstrict.trans_le (mul_le_mul_of_nonneg_left hbern ha.le)

theorem weight_odd_split (m : ℕ) (hm : 10 ≤ m) :
    weight (2 * m + 1) < weight m * weight (m + 1) := by
  rw [weight_succ (2 * m) (by omega), weight_succ m (by omega), ← mul_assoc]
  have hpos := weight_pos (2 * m) (by omega)
  calc
    _ < weight (2 * m) * rho m :=
      mul_lt_mul_of_pos_left (rho_double_lt m (by omega)) hpos
    _ < _ := mul_lt_mul_of_pos_right (weight_even_split m hm) (rho_pos m (by omega))

/-- Every admissible factor of dimension at least twenty can be replaced by
two positive, strictly smaller factors with a strictly larger product. -/
theorem weight_split (d : ℕ) (hd : 20 ≤ d) :
    weight d < weight (d / 2) * weight (d - d / 2) := by
  let m := d / 2
  have hm : 10 ≤ m := by dsimp [m]; omega
  by_cases h : d % 2 = 0
  · have he : d = 2 * m := by dsimp [m]; omega
    have hdiff : d - d / 2 = m := by dsimp [m]; omega
    change weight d < weight m * weight (d - d / 2)
    rw [hdiff, he]
    exact weight_even_split m hm
  · have he : d = 2 * m + 1 := by dsimp [m]; omega
    have hdiff : d - d / 2 = m + 1 := by dsimp [m]; omega
    change weight d < weight m * weight (d - d / 2)
    rw [hdiff, he]
    exact weight_odd_split m hm

theorem weight_nineteen_control : weight 9 * weight 10 < weight 19 := by
  norm_num [weight, Nat.factorial]

#print axioms weight_split
#print axioms weight_nineteen_control
end Family088FactorBound
