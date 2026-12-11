/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: Apache-2.0.
OpenAI Codex assisted with the Lean proof.
-/
import Mathlib

namespace Family156CycleMask
set_option maxRecDepth 20000
set_option maxHeartbeats 0

def vertices : List Nat := List.range 5

def edges : List (Nat × Nat) :=
  vertices.flatMap fun a => (vertices.filter (a < ·)).map fun b => (a, b)

def hasEdge (mask a b : Nat) : Bool :=
  mask.testBit (edges.idxOf (min a b, max a b))

def degreeTwo (mask : Nat) : Bool :=
  vertices.all fun a =>
    ((vertices.filter (fun b => b != a && hasEdge mask a b)).length == 2)

def cycleMask (order : List Nat) : Nat :=
  let arcs := order.zip (order.drop 1 ++ order.take 1)
  (edges.zipIdx).foldl (fun n (edge, i) =>
    if arcs.any (fun (a, b) => (min a b, max a b) == edge) then n + 2 ^ i else n) 0

/-- One orientation for each five-cycle, starting at vertex zero. -/
def cycleOrders : List (List Nat) := [
  [0, 1, 2, 3, 4],
  [0, 1, 2, 4, 3],
  [0, 1, 3, 2, 4],
  [0, 1, 3, 4, 2],
  [0, 1, 4, 2, 3],
  [0, 1, 4, 3, 2],
  [0, 2, 1, 3, 4],
  [0, 2, 1, 4, 3],
  [0, 2, 3, 1, 4],
  [0, 2, 4, 1, 3],
  [0, 3, 1, 2, 4],
  [0, 3, 2, 1, 4]
]

def cycleMasks : List Nat := cycleOrders.map cycleMask

private theorem cycles_cover_block (block : Fin 32) :
    (List.range 32).all
      (fun offset => !degreeTwo (32 * block.val + offset) ||
        cycleMasks.contains (32 * block.val + offset)) = true := by
  fin_cases block <;> rfl

/-- Every degree-two graph on five labeled vertices is encoded by a cycle. -/
theorem member_of_degree_two (m : Nat) (hm : m < 2^10)
    (hdegree : degreeTwo m = true) : m ∈ cycleMasks := by
  let block : Fin 32 := ⟨m / 32, by omega⟩
  have h := List.all_eq_true.mp (cycles_cover_block block) (m % 32)
    (List.mem_range.mpr (Nat.mod_lt _ (by decide)))
  have decomp : 32 * block.val + m % 32 = m := by
    exact Nat.div_add_mod m 32
  simpa [decomp, hdegree] using h

#print axioms member_of_degree_two

end Family156CycleMask
