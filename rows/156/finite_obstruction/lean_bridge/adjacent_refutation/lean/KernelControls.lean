/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: Apache-2.0.
OpenAI Codex assisted with the Lean proof.
-/
import Family156Kernel

open Family156Bridge Family156Binding Family156Certificate Family156Normalize Family156Rup
set_option maxRecDepth 20000
set_option maxHeartbeats 0

/-- A consumer can use the theorem without any certificate hypothesis. -/
example {T Q : Family} (h : FiveFields T Q) (S : Finset Labels) : ¬ Q S :=
  fun hs => no_five_field_ten_label_model ⟨T, Q, h, S, hs⟩

/-- The hypotheses alone allow the model with both families empty. -/
example : FiveFields (fun _ => False) (fun _ => False) where
  tetra_card _ hs := hs.elim
  pure _ ht := ht.elim
  no_boundary _ _ hs _ _ := hs.elim
  complementary _ _ hs _ _ := hs.elim
  pair_count _ _ hs _ _ := hs.elim

/-- Swapping the first two tetrahedron IDs invalidates the root binding. -/
example : checked varTable [(true, 122)] .root = false := rfl

/-- Removing only the final conflict hint fails the same propagation check. -/
example :
    propagate (row (baseSize + stepCount - 1)) ((hints (stepCount - 1)).dropLast.map row) = false :=
  rfl
