/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: Apache-2.0.
OpenAI Codex assisted with the Lean proof.
-/
import Normalize
import CycleMask

namespace Family156AttachCycle
open Family156Bridge Family156Normalize Family156CycleMask

noncomputable section
open scoped Classical

def liftNat (a : Nat) : Labels := Fin.ofNat 10 (a + 5)

def upper : Fin 5 ↪ Labels where
  toFun a := ⟨a.val + 5, by omega⟩
  inj' a b h := Fin.ext (by have := congrArg Fin.val h; change a.val + 5 = b.val + 5 at this; omega)

theorem lift_eq_upper (i : Fin 5) : liftNat i.val = upper i := by
  apply Fin.ext
  change (i.val + 5) % 10 = i.val + 5
  exact Nat.mod_eq_of_lt (by omega)

def pack : List Bool → Nat
  | [] => 0
  | b :: bs => Nat.bit b (pack bs)

theorem pack_bound (bs : List Bool) : pack bs < 2 ^ bs.length := by
  induction bs with
  | nil => decide
  | cons b bs ih => exact Nat.bit_lt_two_pow_succ_iff.mpr ih

theorem pack_lookup (bs : List Bool) (i : Nat) : (pack bs).testBit i = bs[i]?.getD false := by
  induction bs generalizing i with
  | nil => simp [pack]
  | cons b bs ih => cases i <;> simp [pack, Nat.testBit_bit_succ, ih]

def link (T : Family) (a b : Nat) : Bool := decide (T {4, liftNat a, liftNat b})

def sourceMask (T : Family) : Nat :=
  pack (edges.map fun (a, b) => link T a b)

theorem sourceMask_bound (T : Family) : sourceMask T < 2 ^ 10 := by
  simpa only [sourceMask, List.length_map, show edges.length = 10 by decide] using
    pack_bound (edges.map fun (a,b) => link T a b)

private theorem edge_mem (a b : Fin 5) (hne : a ≠ b) :
    (min a.val b.val, max a.val b.val) ∈ edges := by
  fin_cases a <;> fin_cases b <;> first | exact (hne rfl).elim | decide

theorem link_symm (T : Family) (a b : Nat) : link T a b = link T b a := by
  simp only [link, Finset.pair_comm (liftNat a) (liftNat b)]

theorem sourceMask_edge {T : Family} (a b : Fin 5) (hne : a ≠ b) :
    hasEdge (sourceMask T) a.val b.val = link T a.val b.val := by
  rw [hasEdge, sourceMask, pack_lookup, List.getElem?_map,
    List.getElem?_idxOf (edge_mem a b hne)]
  change link T (min a.val b.val) (max a.val b.val) = link T a.val b.val
  by_cases h : a.val ≤ b.val
  · rw [min_eq_left h, max_eq_right h]
  · have hh := Nat.le_of_lt (Nat.lt_of_not_ge h)
    rw [min_eq_right hh, max_eq_left hh, link_symm]

private theorem upper_domain (a : Fin 5) :
    (Finset.univ.erase a).map upper = rootᶜ \ {4, upper a} := by
  fin_cases a <;> decide

private theorem link_count_finset {T Q : Family} (h : FiveFields T Q) (hr : Q root) (a : Fin 5) :
    ((Finset.univ.erase a).filter (fun b => T {4, upper a, upper b})).card = 2 := by
  let p : Finset Labels := {4, upper a}
  have hp : p ⊆ rootᶜ ∧ p.card = 2 := by
    fin_cases a <;> decide
  have hc := h.pair_count root p hr hp.1 hp.2
  rw [← upper_domain, Finset.filter_map, Finset.card_map] at hc
  convert hc using 1
  congr 1
  ext b
  have he : insert (upper b) p = ({4, upper a, upper b} : Finset Labels) := by
    ext x
    simp only [p, Finset.mem_insert, Finset.mem_singleton]
    tauto
  simp only [Finset.mem_filter, Function.comp_def, he]

private theorem link_count_list {T Q : Family} (h : FiveFields T Q) (hr : Q root) (a : Fin 5) :
    ((vertices.filter fun b => b != a.val && hasEdge (sourceMask T) a.val b).length) = 2 := by
  rw [show vertices = (List.finRange 5).map Fin.val by decide, List.filter_map, List.length_map]
  let ok (b : Fin 5) := b.val != a.val && hasEdge (sourceMask T) a.val b.val
  change ((List.finRange 5).filter ok).length = 2
  rw [← List.toFinset_card_of_nodup ((List.nodup_finRange 5).filter ok), List.toFinset_filter]
  convert link_count_finset h hr a using 2
  ext b
  by_cases hb : b = a
  · subst b
    simp [ok]
  · have hab : a ≠ b := Ne.symm hb
    have hval : b.val ≠ a.val := fun he => hb (Fin.ext he)
    simp [ok, hval, hb, sourceMask_edge a b hab, link, lift_eq_upper]

theorem sourceMask_degree {T Q : Family} (h : FiveFields T Q) (hr : Q root) :
    degreeTwo (sourceMask T) = true := by
  apply List.all_eq_true.mpr
  intro n hn
  have hn' : n < 5 := List.mem_range.mp hn
  simpa using link_count_list h hr ⟨n, hn'⟩

theorem sourceMask_is_cycle {T Q : Family} (h : FiveFields T Q) (hr : Q root) :
    sourceMask T ∈ cycleMasks :=
  member_of_degree_two _ (sourceMask_bound T) (sourceMask_degree h hr)

end

#print axioms sourceMask_is_cycle

end Family156AttachCycle
