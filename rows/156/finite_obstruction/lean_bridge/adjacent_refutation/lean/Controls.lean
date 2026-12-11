/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: Apache-2.0.
OpenAI Codex assisted with the Lean proof.
-/
import Normalize
import CycleMask

open Family156Bridge Family156Normalize Family156CycleMask

/-- The two normal-form tetrahedra share a three-face and are distinct. -/
example : (root ∩ neighbor).card = 3 ∧ root ≠ neighbor := by decide

/-- The cycle used by the certificate has degree two on all five vertices. -/
example : degreeTwo (cycleMask [0, 1, 3, 4, 2]) = true := by rfl

/-- The empty graph is excluded by the degree condition. -/
example : degreeTwo 0 = false := by rfl

/-- With Q empty all five fields can hold, so the theorem needs nonemptiness. -/
example : FiveFields (fun _ => False) (fun _ => False) := by
  constructor <;> intros <;> contradiction
