/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: Apache-2.0.
OpenAI Codex assisted with the Lean proof.
-/
import Family156Bridge

namespace Family156SourceClauses
open Family156Bridge

private theorem tetra_carrier {U V : Finset Labels}
    (hUV : U ⊆ V) (hU : U.card = 3) (hV : V.card = 4) :
    ∃ w ∉ U, V = insert w U := by
  have hcard : (V \ U).card = 1 := by
    rw [Finset.card_sdiff_of_subset hUV, hV, hU]
  obtain ⟨w, hw⟩ := Finset.card_eq_one.mp hcard
  have hw' : w ∈ V \ U := by rw [hw]; simp
  refine ⟨w, (Finset.mem_sdiff.mp hw').2, ?_⟩
  rw [← Finset.sdiff_union_of_subset hUV, hw, Finset.singleton_union]

private def carrierLits (U forbidden : Finset Labels) : List Literal :=
  ((List.finRange 10).filter (fun w => !decide (w ∈ forbidden))).map
    (fun w => ⟨true, .tetra (insert w U)⟩)

private theorem carrierLits_contains {U V forbidden : Finset Labels}
    (hUV : U ⊆ V) (hU : U.card = 3) (hV : V.card = 4)
    (hnot : ∀ w ∉ U, V = insert w U → w ∉ forbidden) :
    ⟨true, .tetra V⟩ ∈ carrierLits U forbidden := by
  obtain ⟨w, hw, rfl⟩ := tetra_carrier hUV hU hV
  exact List.mem_map.mpr ⟨w, by simp [hnot w hw rfl], rfl⟩

/-- The same small obligations, using ascending labels in place of sorting
finite sets in the clause generator. This representation is kernel-reducible. -/
def smallClause : Obligation → List Literal
  | .pure U => ⟨false, .triangle U⟩ :: carrierLits U U
  | .boundary S U => ⟨false, .tetra S⟩ :: carrierLits U S
  | .pairPos S P R => ⟨false, .tetra S⟩ ::
      ((List.finRange 10).filter (fun w => decide (w ∈ R))).map
        (fun w => ⟨true, .triangle (insert w P)⟩)
  | .pairNeg S P R => ⟨false, .tetra S⟩ ::
      ((List.finRange 10).filter (fun w => decide (w ∈ R))).map
        (fun w => ⟨false, .triangle (insert w P)⟩)
  | o => clause o

theorem smallClause_sound {T Q : Family} (h : FiveFields T Q) (hne : ∃ S, Q S)
    (o : Obligation) (hw : WellFormed o) : SatClause (model T Q) (smallClause o) := by
  classical
  cases o with
  | pure U =>
    by_cases hu : T U
    · obtain ⟨V, hV, hUV⟩ := h.pure U hu
      exact ⟨⟨true, .tetra V⟩, List.mem_cons.mpr
        (Or.inr (carrierLits_contains hUV hw (h.tetra_card V hV) (fun _ hw _ => hw))), hV⟩
    · exact ⟨⟨false, .triangle U⟩, List.mem_cons_self .., hu⟩
  | boundary S U =>
    by_cases hS : Q S
    · obtain ⟨V, hV, hUV, hVS⟩ := h.no_boundary S U hS hw.2.1 hw.2.2
      have hnot (w : Labels) (_ : w ∉ U) (he : V = insert w U) : w ∉ S := by
        intro hwS
        have hsub : V ⊆ S := he ▸ Finset.insert_subset hwS hw.2.1
        exact hVS (Finset.eq_of_subset_of_card_le hsub (by rw [h.tetra_card V hV, hw.1]))
      exact ⟨⟨true, .tetra V⟩, List.mem_cons.mpr
        (Or.inr (carrierLits_contains hUV hw.2.2 (h.tetra_card V hV) hnot)), hV⟩
    · exact ⟨⟨false, .tetra S⟩, List.mem_cons_self .., hS⟩
  | pairPos S P R =>
    obtain ⟨l, hl, hlSat⟩ := source_satisfies_clause h hne (.pairPos S P R) hw
    exact ⟨l, by
      simpa only [clause, smallClause, List.mem_cons, List.mem_map, Finset.mem_sort,
        List.mem_filter, List.mem_finRange, decide_eq_true_eq, true_and] using hl, hlSat⟩
  | pairNeg S P R =>
    obtain ⟨l, hl, hlSat⟩ := source_satisfies_clause h hne (.pairNeg S P R) hw
    exact ⟨l, by
      simpa only [clause, smallClause, List.mem_cons, List.mem_map, Finset.mem_sort,
        List.mem_filter, List.mem_finRange, decide_eq_true_eq, true_and] using hl, hlSat⟩
  | complementPos | complementNeg | nonempty => exact source_satisfies_clause h hne _ hw

end Family156SourceClauses
