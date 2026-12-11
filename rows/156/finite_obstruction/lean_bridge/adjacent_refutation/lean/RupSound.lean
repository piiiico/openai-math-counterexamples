/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: Apache-2.0.
OpenAI Codex assisted with the Lean proof.
-/
import Family156Bridge
import RupCompute

namespace Family156Rup
set_option maxRecDepth 8000
open Family156Bridge

def Holds (a : Nat → Prop) (c : Clause) : Prop :=
  ∃ l ∈ c, EncodedSatLiteral a l

def All (a : Nat → Prop) : List Clause → Prop
  | [] => True
  | c :: rest => Holds a c ∧ All a rest

private theorem negate_false {a : Nat → Prop} {l : EncodedLiteral}
    (h : EncodedSatLiteral a l) : ¬ EncodedSatLiteral a (negate l) := by
  rcases l with ⟨b, n⟩
  cases b <;> simp_all [negate, EncodedSatLiteral]

private theorem bit_injective : Function.Injective bit := by
  rintro ⟨p, i⟩ ⟨q, j⟩ h
  cases p <;> cases q <;> simp [bit] at h ⊢ <;> omega

private theorem marked_mark (m : Nat) (l k : EncodedLiteral) :
    marked (mark m l) k = (marked m k || decide (l = k)) := by
  simp only [marked, mark, Nat.shiftLeft_eq, Nat.one_mul, Nat.testBit_or, Nat.testBit_two_pow, bit_injective.eq_iff]

private def FalseAt (a : Nat → Prop) (m : Nat) : Prop :=
  ∀ l, marked m l = true → ¬ EncodedSatLiteral a l

private theorem mark_false {a : Nat → Prop} {m : Nat} {l : EncodedLiteral}
    (hm : FalseAt a m) (hl : ¬ EncodedSatLiteral a l) : FalseAt a (mark m l) := by
  intro k hk
  rw [marked_mark, Bool.or_eq_true, decide_eq_true_eq] at hk
  rcases hk with (h | rfl)
  · exact hm k h
  · exact hl

private theorem mask_false {a : Nat → Prop} {c : Clause}
    (h : ∀ l ∈ c, ¬ EncodedSatLiteral a l) : FalseAt a (mask c) := by
  induction c with
  | nil => simp [mask, FalseAt, marked]
  | cons l ls ih =>
    exact mark_false (ih (fun k hk => h k (List.mem_cons_of_mem _ hk)))
      (h l (List.mem_cons_self ..))

private theorem filter_holds {a : Nat → Prop} {excluded : Nat} {c : Clause}
    (hf : FalseAt a excluded) (hc : Holds a c) :
    Holds a (c.filter (fun l => !marked excluded l)) := by
  obtain ⟨l, hl, ht⟩ := hc
  exact ⟨l, List.mem_filter.mpr ⟨hl, by simpa using fun he => hf l he ht⟩, ht⟩

private theorem run_false {a : Nat → Prop} {excluded : Nat} {hints : List Clause}
    (hf : FalseAt a excluded) (hh : All a hints) (hcheck : run excluded hints = true) :
    False := by
  induction hints generalizing excluded with
  | nil => simp [run] at hcheck
  | cons c rest ih =>
    have hs := filter_holds hf hh.1
    generalize heq : c.filter (fun l => !marked excluded l) = survivors at hs
    cases survivors with
    | nil => simp [Holds] at hs
    | cons l tail =>
      rw [run, heq] at hcheck
      cases tail with
      | nil =>
        have ht : EncodedSatLiteral a l := by simpa [Holds] using hs
        exact ih (mark_false hf (negate_false ht)) hh.2 hcheck
      | cons l' tail => simp at hcheck

/-- A checked reverse unit propagation step preserves satisfaction. -/
theorem sound {a : Nat → Prop} {goal : Clause} {hints : List Clause}
    (hh : All a hints) (hcheck : propagate goal hints = true) : Holds a goal := by
  classical
  by_contra hn
  exact run_false (mask_false (fun l hl ht => hn ⟨l, hl, ht⟩)) hh hcheck

example : propagate [] [[(true, 1)], [(false, 1)]] = true := rfl
example : propagate [] [[(true, 1)], [(true, 1)]] = false := rfl
example : propagate [(false, 330)] [[(false, 330)]] = true := rfl

#print axioms sound
end Family156Rup
