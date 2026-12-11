/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: Apache-2.0.
OpenAI Codex assisted with the Lean proof.
-/
import Family156Bridge

namespace Family156Normalize

open Family156Bridge

noncomputable section

open scoped Classical

def pullback (e : Equiv.Perm Labels) (T : Family) : Family :=
  fun S => T (S.map e.toEmbedding)

private theorem map_complement (e : Equiv.Perm Labels) (S : Finset Labels) :
    Sᶜ.map e.toEmbedding = (S.map e.toEmbedding)ᶜ := by
  rw [Finset.compl_eq_univ_sdiff, Finset.map_sdiff, Finset.map_univ_equiv,
    Finset.compl_eq_univ_sdiff]

/-- Relabeling preserves all five hypotheses, including the full boundary condition. -/
theorem pullback_five_fields (e : Equiv.Perm Labels) {T Q : Family}
    (h : FiveFields T Q) : FiveFields (pullback e T) (pullback e Q) where
  tetra_card S hS := by
    simpa using h.tetra_card (S.map e.toEmbedding) hS
  pure U hU := by
    obtain ⟨W, hW, hUW⟩ := h.pure (U.map e.toEmbedding) hU
    obtain ⟨S, rfl⟩ := e.finsetCongr.surjective W
    exact ⟨S, hW, Finset.map_subset_map.mp hUW⟩
  no_boundary S U hS hUS hU := by
    obtain ⟨W, hW, hUW, hWS⟩ :=
      h.no_boundary (S.map e.toEmbedding) (U.map e.toEmbedding) hS
        (Finset.map_subset_map.mpr hUS) (by simpa using hU)
    obtain ⟨V, rfl⟩ := e.finsetCongr.surjective W
    exact ⟨V, hW, Finset.map_subset_map.mp hUW, fun heq => hWS (congrArg _ heq)⟩
  complementary S U hS hUS hU := by
    have hin : U.map e.toEmbedding ⊆ (S.map e.toEmbedding)ᶜ := by
      rw [← map_complement]
      exact Finset.map_subset_map.mpr hUS
    simpa only [pullback, Finset.map_sdiff, map_complement] using
      h.complementary (S.map e.toEmbedding) (U.map e.toEmbedding) hS hin
        (by simpa using hU)
  pair_count S P hS hPS hP := by
    have hin : P.map e.toEmbedding ⊆ (S.map e.toEmbedding)ᶜ := by
      rw [← map_complement]
      exact Finset.map_subset_map.mpr hPS
    have count := h.pair_count (S.map e.toEmbedding) (P.map e.toEmbedding) hS hin
      (by simpa using hP)
    have mapped := Finset.map_filter (s := Sᶜ \ P) (f := e)
      (p := fun w => pullback e T (insert w P))
    have mappedCount := congrArg Finset.card mapped
    simp only [Finset.card_map, Finset.map_sdiff, map_complement, Function.comp_def,
      pullback, Finset.map_insert, Equiv.toEmbedding_apply, Equiv.apply_symm_apply] at mappedCount
    simpa only [pullback, Finset.map_insert, Equiv.toEmbedding_apply] using mappedCount.trans count

/-- Finsets of equal size can be carried to each other by a permutation. -/
theorem exists_map_eq_of_card_eq {S T : Finset Labels} (h : S.card = T.card) :
    ∃ e : Equiv.Perm Labels, S.map e.toEmbedding = T := by
  let inside := Finset.equivOfCardEq h
  let outside : {x : Labels // x ∉ S} ≃ {x : Labels // x ∉ T} :=
    Fintype.equivOfCardEq (by simp [Fintype.card_subtype_compl, h])
  let e := Equiv.subtypeCongr inside outside
  refine ⟨e, Finset.eq_of_subset_of_card_le ?_ (by simpa using h.ge)⟩
  intro y hy
  obtain ⟨x, hx, rfl⟩ := Finset.mem_map.mp hy
  change e x ∈ T
  have he : e x = (inside ⟨x, hx⟩ : Labels) := by
    simp [e, Equiv.subtypeCongr, Equiv.sumCompl_symm_apply_of_pos hx]
  rw [he]
  exact (inside ⟨x, hx⟩).property

/-- Any model with a nonempty tetrahedron family can fix the chosen tetrahedron. -/
theorem normalize_root {T Q : Family} (h : FiveFields T Q) (hne : ∃ S, Q S)
    (root : Finset Labels) (hroot : root.card = 4) :
    ∃ T' Q', FiveFields T' Q' ∧ Q' root := by
  obtain ⟨S, hS⟩ := hne
  obtain ⟨e, he⟩ := exists_map_eq_of_card_eq (hroot.trans (h.tetra_card S hS).symm)
  exact ⟨pullback e T, pullback e Q, pullback_five_fields e h, by simpa [pullback, he] using hS⟩


def root : Finset Labels := {0, 1, 2, 3}
def face : Finset Labels := {0, 1, 2}
def neighbor : Finset Labels := insert 4 face

private theorem map_eq_self_of_fixes (e : Equiv.Perm Labels) (S : Finset Labels)
    (hf : ∀ i ∈ S, e i = i) : S.map e.toEmbedding = S := by
  refine Finset.eq_of_subset_of_card_le ?_ (by simp)
  intro y hy
  obtain ⟨x, hx, rfl⟩ := Finset.mem_map.mp hy
  change e x ∈ S
  rwa [hf x hx]

/-- Nonemptiness and the full boundary condition let us fix a tetrahedron
and one adjacent tetrahedron by a single relabeling of the original model. -/
theorem normalize_adjacent {T Q : Family} (h : FiveFields T Q) (hne : ∃ S, Q S) :
    ∃ T' Q', FiveFields T' Q' ∧ Q' root ∧ Q' neighbor := by
  obtain ⟨U, V, hv, hR⟩ := normalize_root h hne root (by decide)
  have hFR : face ⊆ root := by decide
  have hFc : face.card = 3 := by decide
  obtain ⟨S, hS, hFS, hSR⟩ := hv.no_boundary root face hR hFR hFc
  have hSc := hv.tetra_card S hS
  have hdiff : (S \ face).card = 1 := by
    rw [Finset.card_sdiff_of_subset hFS, hSc, hFc]
  obtain ⟨w, hw⟩ := Finset.card_eq_one.mp hdiff
  have hSeq : S = insert w face := by
    rw [← Finset.sdiff_union_of_subset hFS, hw, Finset.singleton_union]
  have hwR : w ∉ root := by
    intro hmem
    have hsub : S ⊆ root := hSeq ▸ Finset.insert_subset hmem hFR
    exact hSR (Finset.eq_of_subset_of_card_le hsub (by rw [hSc]; decide))
  let e : Equiv.Perm Labels := Equiv.swap 4 w
  have hnot4 : (4 : Labels) ∉ root := by decide
  have hfix (i : Labels) (hi : i ∈ root) : e i = i :=
    Equiv.swap_apply_of_ne_of_ne (ne_of_mem_of_not_mem hi hnot4) (ne_of_mem_of_not_mem hi hwR)
  have heR := map_eq_self_of_fixes e root hfix
  have heF := map_eq_self_of_fixes e face (fun i hi => hfix i (hFR hi))
  have heN : neighbor.map e.toEmbedding = S := by
    rw [neighbor, Finset.map_insert, heF, hSeq]
    change insert (Equiv.swap (4 : Labels) w 4) face = insert w face
    rw [Equiv.swap_apply_left]
  exact ⟨pullback e U, pullback e V, pullback_five_fields e hv,
    by simpa [pullback, heR] using hR, by simpa [pullback, heN] using hS⟩

#print axioms pullback_five_fields
#print axioms normalize_root
#print axioms normalize_adjacent

end

end Family156Normalize
