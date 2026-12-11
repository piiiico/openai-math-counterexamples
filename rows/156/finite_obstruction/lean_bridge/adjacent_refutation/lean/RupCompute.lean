/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: Apache-2.0.
OpenAI Codex assisted with the Lean checker.
-/

namespace Family156Rup

abbrev RupLiteral := Bool × Nat
abbrev Clause := List (Bool × Nat)

def negate (l : RupLiteral) : RupLiteral := (!l.1, l.2)

def bit (l : RupLiteral) : Nat := 2 * l.2 + l.1.toNat

def mark (m : Nat) (l : RupLiteral) : Nat := m ||| (1 <<< bit l)

def marked (m : Nat) (l : RupLiteral) : Bool := m.testBit (bit l)

def mask : Clause → Nat
  | [] => 0
  | l :: ls => mark (mask ls) l

def run (excluded : Nat) : List Clause → Bool
  | [] => false
  | c :: rest =>
    match c.filter (fun l => !marked excluded l) with
    | [] => true
    | [l] => run (mark excluded (negate l)) rest
    | _ => false

def propagate (goal : Clause) (hints : List Clause) : Bool := run (mask goal) hints

end Family156Rup
