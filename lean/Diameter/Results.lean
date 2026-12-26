module

public import Diameter.AlgebraLarge
public import Diameter.Even
public import Diameter.EvenUniform
public import Diameter.GraphOptimal
public import Diameter.SaturationLocal
public import Diameter.OddSolution
public import Diameter.SmallSix
public import Diameter.AlgebraInterpolation

/-!
# Diameter-product results by range

This file collects the unconditional geometric results. The graph conclusion
does not require knowledge of the coordinates of an optimum. Rigidity at
even orders is a separate problem.
-/

@[expose] public section
namespace Erdos1045

/-- No assumption on the labeling or the boundary order is needed. -/
theorem extremal_diameter_pattern {m : ℕ} (hn : 64 ≤ m)
    {x : Fin (2*m) → ℂ} (hx : Optimal x) :
    let w := (m + 1) / 3
    Word.ThreeLeaf x (2*w-1) (2*(m-2*w)-1) (2*w-1) := by
  letI : NeZero m := ⟨by omega⟩
  exact Word.graph_large (by omega) hx

end Erdos1045
