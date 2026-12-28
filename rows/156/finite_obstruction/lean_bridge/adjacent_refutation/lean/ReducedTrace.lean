/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: Apache-2.0.
OpenAI Codex assisted with the Lean proof.
-/
import ReducedCertificateData

namespace Family156Certificate
set_option maxHeartbeats 0
set_option maxRecDepth 20000

private def checkTraceBlock (block : Nat) : Bool :=
  (List.range 10).all fun offset =>
    let step := block * 10 + offset
    !decide (step < stepCount) || verified step

private theorem trace_block_0 : checkTraceBlock 0 = true := rfl
private theorem trace_block_1 : checkTraceBlock 1 = true := rfl
private theorem trace_block_2 : checkTraceBlock 2 = true := rfl
private theorem trace_block_3 : checkTraceBlock 3 = true := rfl
private theorem trace_block_4 : checkTraceBlock 4 = true := rfl
private theorem trace_block_5 : checkTraceBlock 5 = true := rfl
private theorem trace_block_6 : checkTraceBlock 6 = true := rfl
private theorem trace_block_7 : checkTraceBlock 7 = true := rfl
private theorem trace_block_8 : checkTraceBlock 8 = true := rfl
private theorem trace_block_9 : checkTraceBlock 9 = true := rfl
private theorem trace_block_10 : checkTraceBlock 10 = true := rfl
private theorem trace_block_11 : checkTraceBlock 11 = true := rfl
private theorem trace_block_12 : checkTraceBlock 12 = true := rfl

private theorem traceBlocks : ∀ b : Nat, b < 13 → checkTraceBlock b = true := by
  intro b hb
  match b with
  | 0 => exact trace_block_0
  | 1 => exact trace_block_1
  | 2 => exact trace_block_2
  | 3 => exact trace_block_3
  | 4 => exact trace_block_4
  | 5 => exact trace_block_5
  | 6 => exact trace_block_6
  | 7 => exact trace_block_7
  | 8 => exact trace_block_8
  | 9 => exact trace_block_9
  | 10 => exact trace_block_10
  | 11 => exact trace_block_11
  | 12 => exact trace_block_12
  | _ + 13 => exfalso; omega

theorem trace_verified : (List.range stepCount).all verified = true := by
  apply List.all_eq_true.mpr
  intro s hs
  have h : s < stepCount := List.mem_range.mp hs
  have hb := List.all_eq_true.mp (traceBlocks (s / 10) (by change s < 130 at h; omega)) (s % 10)
    (List.mem_range.mpr (Nat.mod_lt _ (by decide)))
  change (!decide (s / 10 * 10 + s % 10 < stepCount) ||
    verified (s / 10 * 10 + s % 10)) = true at hb
  have hs' : s / 10 * 10 + s % 10 = s := by
    rw [Nat.mul_comm]
    exact Nat.div_add_mod s 10
  rw [hs'] at hb
  have ht : decide (s < stepCount) = true := decide_eq_true h
  rw [ht] at hb
  exact hb

theorem finish_empty : row (baseSize + stepCount - 1) = [] := rfl

theorem truncated_final_fails :
    Family156Rup.propagate (row (baseSize + stepCount - 1)) [] = false := rfl

#print axioms trace_verified
end Family156Certificate
