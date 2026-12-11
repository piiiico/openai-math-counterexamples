/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: MIT.
OpenAI Codex assisted with the Lean proof.
-/
import UnrestrictedProducts

open Family088

example : simplexWeight 20 < simplexWeight 10 * simplexWeight 10 :=
  simplexWeight_split 20 (by decide)

example : simplexWeight 21 < simplexWeight 10 * simplexWeight 11 :=
  simplexWeight_split 21 (by decide)

example : simplexWeight 9 * simplexWeight 10 < simplexWeight 19 := by
  rw [simplexWeight_eq_weight 9 (by decide), simplexWeight_eq_weight 10 (by decide),
    simplexWeight_eq_weight 19 (by decide)]
  exact Family088FactorBound.weight_nineteen_control

example : IsGreatest (admissibleProducts 0) 1 := by
  rw [← cappedValue_zero]
  exact cappedValue_greatest 0 (by decide)

example : IsGreatest (admissibleProducts 20) (simplexWeight 10 * simplexWeight 10) := by
  have h : cappedValue 20 = simplexWeight 10 * simplexWeight 10 := by
    rw [cappedValue_agrees 20 (by decide)]
    decide +kernel
  rw [← h]
  exact cappedValue_greatest 20 (by decide)

example : IsGreatest (admissibleProducts 113) (simplexWeight 13 * cappedValue 100) := by
  exact unrestricted_product_periodicity 100 (by decide)

example : ¬ IsGreatest (admissibleProducts 112) (simplexWeight 13 * cappedValue 99) := by
  intro h
  have hmem := (cappedValue_greatest 112 (by decide)).1
  exact (not_le_of_gt cappedValue_boundary) (h.2 hmem)
