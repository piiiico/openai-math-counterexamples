/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: Apache-2.0.
OpenAI Codex assisted with the Lean proof.
-/
import CycleNormal
import SourceClauses
import RupSound

namespace Family156Binding
open Family156Bridge Family156Normalize Family156AttachCycle Family156CycleNormal
open Family156SourceClauses Family156Rup
open Family156CycleMask (hasEdge)

private def finsetKey (s : Finset Labels) : List Bool :=
  (List.finRange 10).map (fun i => decide (i ∈ s))

private theorem finsetKey_inj : Function.Injective finsetKey := by
  intro s t h
  ext x
  have hx := List.map_inj_left.mp h x (List.mem_finRange x)
  simpa only [decide_eq_true_eq] using Iff.of_eq (congrArg (· = true) hx)

private def varKey : Var → Bool × List Bool
  | .triangle u => (false, finsetKey u)
  | .tetra s => (true, finsetKey s)

private theorem varKey_inj : Function.Injective varKey := by
  intro u v h
  cases u <;> cases v <;> simp_all only [varKey, Prod.mk.injEq, Bool.false_eq_true,
    Bool.true_eq_false, false_and, true_and, finsetKey_inj.eq_iff]

private def literalKey (l : Literal) : Bool × (Bool × List Bool) :=
  (l.positive, varKey l.var)

private theorem literalKey_inj : Function.Injective literalKey := by
  rintro ⟨p,u⟩ ⟨q,v⟩ h
  simpa only [literalKey, Prod.mk.injEq, varKey_inj.eq_iff, Literal.mk.injEq] using h

def varAt (varTable : Array Var) (number : Nat) : Var :=
  varTable[number - 1]?.getD (.tetra ∅)

def decode (varTable : Array Var) (l : EncodedLiteral) : Literal :=
  ⟨l.1, varAt varTable l.2⟩

def assignment (varTable : Array Var) (T Q : Family) (number : Nat) : Prop :=
  model T Q (varAt varTable number)

inductive Justification where
  | source (o : Obligation)
  | root
  | neighbor
  | link (a b : Fin 5)
  | opposite (U : Finset Labels) (a b : Fin 5)

def Valid : Justification → Prop
  | .source o => WellFormed o
  | .root | .neighbor => True
  | .link a b => a ≠ b
  | .opposite U a b =>
      a ≠ b ∧ U ⊆ rootᶜ ∧ U.card = 3 ∧ rootᶜ \ U = {4, upper a, upper b}

instance (j : Justification) : Decidable (Valid j) := by
  cases j <;> unfold Valid <;> infer_instance

def semanticClause : Justification → List Literal
  | .source o => smallClause o
  | .root => [⟨true, .tetra root⟩]
  | .neighbor => [⟨true, .tetra neighbor⟩]
  | .link a b => [⟨hasEdge canonicalMask a.val b.val, .triangle {4, upper a, upper b}⟩]
  | .opposite U a b => [⟨!hasEdge canonicalMask a.val b.val, .triangle U⟩]

theorem semanticClause_sound {T Q : Family} (h : FiveFields T Q) (hr : Q root)
    (hn : Q neighbor) (hl : Link T) (j : Justification) (hj : Valid j) :
    SatClause (model T Q) (semanticClause j) := by
  cases j with
  | source o => exact smallClause_sound h ⟨_, hr⟩ o hj
  | root => exact ⟨_, List.mem_cons_self .., hr⟩
  | neighbor => exact ⟨_, List.mem_cons_self .., hn⟩
  | link a b =>
    have hlink := hl a b hj
    refine ⟨_, List.mem_cons_self .., ?_⟩
    cases he : hasEdge canonicalMask a.val b.val <;>
      simp_all [SatLiteral, model]
  | opposite U a b =>
    obtain ⟨hab, hU, hcard, hcomp⟩ := hj
    have hop := h.complementary root U hr hU hcard
    rw [hcomp] at hop
    have hlink := hl a b hab
    refine ⟨_, List.mem_cons_self .., ?_⟩
    cases he : hasEdge canonicalMask a.val b.val <;>
      simp_all [SatLiteral, model]

def checked (varTable : Array Var) (c : Clause) (j : Justification) : Bool :=
  decide (Valid j) &&
    decide (c.map (literalKey ∘ decode varTable) = (semanticClause j).map literalKey)

theorem checked_sound {T Q : Family} {varTable : Array Var} {c : Clause} {j : Justification}
    (h : FiveFields T Q) (hr : Q root) (hn : Q neighbor) (hl : Link T)
    (hc : checked varTable c j = true) : Holds (assignment varTable T Q) c := by
  simp only [checked, Bool.and_eq_true, decide_eq_true_eq, ← List.map_map] at hc
  have hs := semanticClause_sound h hr hn hl j hc.1
  have he := (List.map_inj_right (f := literalKey) (fun _ _ he => literalKey_inj he)).mp hc.2
  rw [← he] at hs
  obtain ⟨l, hmem, ht⟩ := hs
  obtain ⟨n, hnc, rfl⟩ := List.mem_map.mp hmem
  exact ⟨n, hnc, ht⟩

#print axioms checked_sound
end Family156Binding
