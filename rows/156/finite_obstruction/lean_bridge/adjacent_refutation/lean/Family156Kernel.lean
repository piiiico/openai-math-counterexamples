/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: Apache-2.0.
OpenAI Codex assisted with the Lean proof.
-/
import ReducedBase
import ReducedTrace

namespace Family156Certificate

open Family156Bridge Family156Normalize Family156CycleNormal Family156Rup Family156Binding

set_option maxRecDepth 20000

private theorem allMap {a : Nat → Prop} {f : Nat → Clause} {ids : List Nat}
    (h : ∀ i ∈ ids, Holds a (f i)) : All a (ids.map f) := by
  induction ids with
  | nil => trivial
  | cons i rest ih =>
    exact ⟨h i (List.mem_cons_self ..), ih (fun j hj => h j (List.mem_cons_of_mem _ hj))⟩

private theorem checked_add {a : Nat → Prop} {k : Nat}
    (h : ∀ i < baseSize + k, Holds a (row i))
    (hk : k < stepCount) : ∀ i < baseSize + (k + 1), Holds a (row i) := by
  intro i hi
  by_cases hlt : i < baseSize + k
  · exact h i hlt
  · have he : i = baseSize + k := by omega
    subst i
    have hvalid := List.all_eq_true.mp trace_verified k (List.mem_range.mpr hk)
    change ((hints k).all (· < baseSize + k) &&
      propagate (row (baseSize + k)) ((hints k).map row)) = true at hvalid
    simp only [Bool.and_eq_true] at hvalid
    obtain ⟨hbound, hprop⟩ := hvalid
    have exceeds_none (j : Nat) (hj : j ∈ hints k) : j < baseSize + k :=
      of_decide_eq_true (List.all_eq_true.mp hbound j hj)
    have hprior : All a ((hints k).map row) :=
      allMap (f := row) (ids := hints k) (fun j hj => h j (exceeds_none j hj))
    exact sound (goal := row (baseSize + k)) hprior hprop

theorem reduced_unsat (a : Nat → Prop) (hbase : ∀ i < baseSize, Holds a (row i)) : False := by
  have h (k : Nat) (hk : k ≤ stepCount) : ∀ i < baseSize + k, Holds a (row i) := by
    induction k with
    | zero => simpa using hbase
    | succ k ih => exact checked_add (ih (Nat.le_of_succ_le hk)) (Nat.lt_of_succ_le hk)
  have final := h stepCount (Nat.le_refl stepCount) _ (show baseSize + stepCount - 1 < _ by decide)
  rw [finish_empty] at final
  simp only [Holds, List.not_mem_nil, false_and, exists_false] at final

/-- The exact five fields of the ten-label problem force the tetrahedron family
to be empty, even with the downward-closure field omitted. -/
theorem no_five_field_ten_label_model :
    ¬ ∃ T Q : Family, FiveFields T Q ∧ ∃ S, Q S := by
  rintro ⟨T, Q, h, hne⟩
  obtain ⟨T', Q', h', hroot, hneighbor⟩ := normalize_adjacent h hne
  obtain ⟨T'', Q'', h'', hroot', hneighbor', hcycle⟩ := normalize_cycle h' hroot hneighbor
  exact reduced_unsat (assignment varTable T'' Q'') (source_holds h'' hroot' hneighbor' hcycle)

#print axioms reduced_unsat
#print axioms no_five_field_ten_label_model
end Family156Certificate
