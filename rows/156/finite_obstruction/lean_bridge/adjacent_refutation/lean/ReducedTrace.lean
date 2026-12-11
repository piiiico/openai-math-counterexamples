/-
Copyright (c) 2026 Alexander Richard Towell. SPDX-License-Identifier: Apache-2.0.
OpenAI Codex assisted with the Lean proof.
-/
import ReducedCertificateData

namespace Family156Certificate
set_option maxHeartbeats 0
set_option maxRecDepth 20000

theorem trace_verified : (List.range stepCount).all verified = true := rfl

theorem finish_empty : row (baseSize + stepCount - 1) = [] := rfl

theorem truncated_final_fails :
    Family156Rup.propagate (row (baseSize + stepCount - 1)) [] = false := rfl

#print axioms trace_verified
end Family156Certificate
