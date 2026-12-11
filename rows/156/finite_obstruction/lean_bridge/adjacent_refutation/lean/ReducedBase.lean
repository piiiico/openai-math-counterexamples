/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: Apache-2.0.
OpenAI Codex assisted with the Lean proof.
-/
import ReducedBaseChecks

namespace Family156Certificate
open Family156Bridge Family156Normalize Family156CycleNormal Family156Rup Family156Binding
set_option maxHeartbeats 0
set_option maxRecDepth 20000

theorem source_holds {T Q : Family} (h : FiveFields T Q) (hr : Q root)
    (hn : Q neighbor) (hl : Link T) :
    ∀ i < baseSize, Holds (assignment varTable T Q) (row i) := by
  intro i hi
  have valid := List.all_eq_true.mp base_verified i (List.mem_range.mpr hi)
  unfold justified at valid
  split at valid
  · exact checked_sound h hr hn hl valid
  · contradiction

#print axioms source_holds
end Family156Certificate
