import Lean
import Solution

open Lean

def targetStatement : Prop := ∀ n : ℕ, Erdos1045.M n = Erdos1045.erdos_1045.answer n

example (n : ℕ) : sSup {d | ∃ z : Fin n → ℂ, (∀ i j, ‖z i - z j‖ ≤ 2) ∧
    (∏ i, ∏ j ∈ Finset.univ.erase i, ‖z i - z j‖) = d} =
    Erdos1045.erdos_1045.answer n := Erdos1045.erdos_1045 n

run_cmd do
  let env ← getEnv
  let some (.thmInfo thm) := env.find? `Erdos1045.erdos_1045
    | throwError "missing value theorem"
  let some (.defnInfo tgt) := env.find? `targetStatement
    | throwError "missing reference statement"
  unless thm.type == tgt.value && thm.levelParams.isEmpty do
    throwError "unexpected theorem type or universes"
  if thm.value.hasSorry then throwError "admitted term"
  logInfo "The value theorem has the reference type."

/-- Inspect the project definitions on the right side of the equality.
We include type dependencies and leave proofs opaque. -/
partial def projectDeps (env : Environment) (n : Name) (seen : NameSet := {}) : NameSet := Id.run do
  if seen.contains n || !(`Erdos1045).isPrefixOf n then return seen
  let mut acc := seen.insert n
  if let some info := env.find? n then
    for m in info.type.getUsedConstants do acc := projectDeps env m acc
    if let .defnInfo defn := info then
      for m in defn.value.getUsedConstants do acc := projectDeps env m acc
  return acc

run_cmd do
  let deps := projectDeps (← getEnv) `Erdos1045.erdos_1045.answer
  for n in [`Erdos1045.M, `Erdos1045.Δ, `Erdos1045.Optimal, `Erdos1045.Feasible] do
    if deps.contains n then throwError "The formula refers to {n}"
  for n in [`Erdos1045.Barrier.readout, `Erdos1045.Decode.Reader.partials,
            `Erdos1045.Penalty.loss, `Erdos1045.Gap.polynomial] do
    unless deps.contains n do throwError "Cannot see expected dependency {n}"
  logInfo m!"Inspected {deps.toList.length} project dependencies of the formula."

#print Erdos1045.erdos_1045.answer
#print Erdos1045.Decode.answer
#print Erdos1045.Decode.reader
#print Erdos1045.Decode.degreeBound
#print axioms Erdos1045.erdos_1045
#print axioms Erdos1045.distance_product_value
#print axioms Erdos1045.answer_attained
#print axioms Erdos1045.answer_upper
#print axioms Erdos1045.Decode.winner_optimal
#print axioms Erdos1045.Decode.winners_nonempty
#print axioms Erdos1045.Decode.sizes
#print axioms Erdos1045.Decode.accepted_card
#print axioms Erdos1045.Decode.reader_bound
#print axioms Erdos1045.Decode.Reader.card_extensions
#print axioms Erdos1045.Decode.Reader.card_partials
#print axioms Erdos1045.Barrier.exists_recovery
#print axioms Erdos1045.barrierValuePoly_aeval
#print axioms Erdos1045.barrierValuePoly_ne_zero
#print axioms Erdos1045.barrierValuePoly_degree
#print axioms Erdos1045.M_minpoly_degree_le
#print axioms Erdos1045.exists_optimal_numberField
#print axioms Erdos1045.Gap.separated
#print axioms Erdos1045.grid_stopping
#print axioms Erdos1045.M_eq_explicitValue
#print axioms Erdos1045.explicitValue_spec

def main : IO Unit := pure ()
