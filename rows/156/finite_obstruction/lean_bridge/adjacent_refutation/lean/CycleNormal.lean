/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: Apache-2.0.
OpenAI Codex assisted with the Lean proof.
-/
import AttachCycle

namespace Family156CycleNormal
open Family156Bridge Family156Normalize Family156CycleMask Family156AttachCycle
noncomputable section

def canonicalOrder : List Nat := [0, 1, 3, 4, 2]
def canonicalMask : Nat := cycleMask canonicalOrder

/-- Send vertex number `canonicalOrder[k]` to vertex number `order[k]`. -/
def image (order : List Nat) (i : Fin 5) : Fin 5 :=
  Fin.ofNat 5 (order[canonicalOrder.idxOf i.val]?.getD 0)

private theorem image_bijective {order : List Nat} (h : order ∈ cycleOrders) :
    Function.Bijective (image order) := by
  change (∀ a b, image order a = image order b → a = b) ∧ (∀ b, ∃ a, image order a = b)
  simp only [cycleOrders, List.mem_cons, List.not_mem_nil, or_false] at h
  rcases h with (rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl) <;> decide

private theorem image_edges {order : List Nat} (h : order ∈ cycleOrders) :
    ∀ a b : Fin 5, a ≠ b →
    hasEdge (cycleMask order) (image order a).val (image order b).val =
      hasEdge canonicalMask a.val b.val := by
  simp only [cycleOrders, List.mem_cons, List.not_mem_nil, or_false] at h
  rcases h with (rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl) <;> decide

def Link (T : Family) : Prop :=
  ∀ a b : Fin 5, a ≠ b →
    (T {4, upper a, upper b} ↔ hasEdge canonicalMask a.val b.val = true)

theorem normalize_cycle {T Q : Family} (h : FiveFields T Q) (hr : Q root) (hn : Q neighbor) :
    ∃ T' Q', FiveFields T' Q' ∧ Q' root ∧ Q' neighbor ∧ Link T' := by
  obtain ⟨order, horder, hmask⟩ := List.mem_map.mp (sourceMask_is_cycle h hr)
  let p : Equiv.Perm (Fin 5) := Equiv.ofBijective (image order) (image_bijective horder)
  let e : Equiv.Perm Labels := p.viaEmbedding upper
  have hfix (x : Labels) (hx : x.val < 5) : e x = x := by
    apply Equiv.Perm.viaEmbedding_apply_of_notMem
    rintro ⟨y, rfl⟩
    change y.val + 5 < 5 at hx
    omega
  have hr' : root.map e.toEmbedding = root := by
    simp only [root, Finset.map_insert, Finset.map_singleton, Equiv.toEmbedding_apply,
      hfix _ (show (0 : Labels).val < 5 by decide), hfix _ (show (1 : Labels).val < 5 by decide),
      hfix _ (show (2 : Labels).val < 5 by decide), hfix _ (show (3 : Labels).val < 5 by decide)]
  have hn' : neighbor.map e.toEmbedding = neighbor := by
    simp only [neighbor, face, Finset.map_insert, Finset.map_singleton, Equiv.toEmbedding_apply,
      hfix _ (show (0 : Labels).val < 5 by decide), hfix _ (show (1 : Labels).val < 5 by decide),
      hfix _ (show (2 : Labels).val < 5 by decide), hfix _ (show (4 : Labels).val < 5 by decide)]
  refine ⟨pullback e T, pullback e Q, pullback_five_fields e h, ?_, ?_, ?_⟩
  · simpa only [pullback, hr'] using hr
  · simpa only [pullback, hn'] using hn
  · intro a b hne
    have hupper (x : Fin 5) : e (upper x) = upper (image order x) :=
      Equiv.Perm.viaEmbedding_apply p upper x
    simp only [pullback, Finset.map_insert, Finset.map_singleton, Equiv.toEmbedding_apply,
      hfix _ (show (4 : Labels).val < 5 by decide), hupper]
    have hdistinct : image order a ≠ image order b := p.injective.ne hne
    have he := (sourceMask_edge (T := T) _ _ hdistinct).symm
    rw [← hmask] at he
    have hf := he.trans (image_edges horder a b hne)
    simpa only [link, lift_eq_upper, decide_eq_true_eq] using
      Iff.of_eq (congrArg (· = true) hf)

#print axioms normalize_cycle
end
end Family156CycleNormal
