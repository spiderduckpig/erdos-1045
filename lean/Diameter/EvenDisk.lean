module

public import Diameter.Defs
public import Diameter.Base
public import Diameter.EvenCut
public import Mathlib.Analysis.InnerProductSpace.Basic
public import Mathlib.Tactic.Linarith

/-!
# The quadratic perturbation of a configuration in a unit disk

The velocity `(z - c) ^ 2` takes the same value at both ends of every diameter
of a disk centered at `c`. It cannot be constant at three distinct sites.
-/

@[expose] public section

open Filter Topology

namespace Erdos1045

variable {n : ℕ} {z : Fin n → ℂ} {c : ℂ}

/-- A diameter pair of a unit disk consists of antipodes. -/
theorem antipodes_of_unit_disk {x y : ℂ} (hx : ‖x - c‖ ≤ 1) (hy : ‖y - c‖ ≤ 1)
    (hd : ‖x - y‖ = 2) : x - c = -(y - c) := by
  have hp := parallelogram_law_with_norm ℂ (x - c) (y - c)
  rw [sub_sub_sub_cancel_right, hd] at hp
  have hx' : ‖x - c‖ ^ 2 ≤ 1 := pow_le_one₀ (norm_nonneg _) hx
  have hy' : ‖y - c‖ ^ 2 ≤ 1 := pow_le_one₀ (norm_nonneg _) hy
  apply eq_neg_of_add_eq_zero_left
  apply norm_eq_zero.mp
  apply (sq_nonpos_iff _).mp
  linarith

private theorem exists_ne_sq_sub (hn : 3 ≤ n) (hinj : Function.Injective z) (c : ℂ) :
    ∃ i j, (z i - c) ^ 2 ≠ (z j - c) ^ 2 := by
  let i : Fin n := ⟨0, by omega⟩
  let j : Fin n := ⟨1, by omega⟩
  let k : Fin n := ⟨2, by omega⟩
  have hij : i ≠ j := fun h => (by decide : (0 : ℕ) ≠ 1) (congrArg Fin.val h)
  have hik : i ≠ k := fun h => (by decide : (0 : ℕ) ≠ 2) (congrArg Fin.val h)
  have hjk : j ≠ k := fun h => (by decide : (1 : ℕ) ≠ 2) (congrArg Fin.val h)
  by_contra! h
  have hneg (a : Fin n) (ha : i ≠ a) : z i - c = -(z a - c) :=
    (sq_eq_sq_iff_eq_or_eq_neg.mp (h i a)).resolve_left
      (fun he => ha (hinj (sub_left_inj.mp he)))
  exact hjk (hinj (sub_left_inj.mp (neg_injective ((hneg j hij).symm.trans (hneg k hik)))))

/-- Arbitrarily small complex parameters strictly improve the product while keeping
the diameter bound, for every set of at least three distinct sites in a unit disk. -/
theorem frequently_improvement_of_unit_disk (hn : 3 ≤ n) (hinj : Function.Injective z)
    (h : ∀ i, ‖z i - c‖ ≤ 1) :
    ∃ᶠ t in 𝓝 (0 : ℂ), Feasible (fun i => z i + t * (z i - c) ^ 2) ∧
      Δ z < Δ (fun i => z i + t * (z i - c) ^ 2) := by
  have hf : Feasible z := by
    intro i j
    rw [← sub_sub_sub_cancel_right (z i) (z j) c]
    exact Feasible.of_norm_le_one (z := fun i => z i - c) h i j
  apply frequently_improvement_of_velocity hf (Δ_pos_iff.mpr hinj)
    (fun i => (z i - c) ^ 2) (exists_ne_sq_sub hn hinj c)
  intro i j hd
  exact sq_eq_sq_iff_eq_or_eq_neg.mpr (.inr (antipodes_of_unit_disk (h i) (h j) hd))

/-- No configuration of three or more sites contained in a closed unit disk attains
the maximum, even if repeated sites are allowed. -/
theorem Δ_lt_M_of_unit_disk (hn : 3 ≤ n) (h : ∀ i, ‖z i - c‖ ≤ 1) :
    Δ z < M n := by
  by_cases hinj : Function.Injective z
  · obtain ⟨t, ht, hgt⟩ := (frequently_improvement_of_unit_disk hn hinj h).exists
    exact hgt.trans_le (Δ_le_M ht)
  · exact (le_of_not_gt (mt Δ_pos_iff.mp hinj)).trans_lt (M_pos n)

/-- Every center has some optimal site at distance strictly greater than one. -/
theorem Optimal.exists_one_lt_norm_sub (hz : Optimal z) (hn : 3 ≤ n) (c : ℂ) :
    ∃ i, 1 < ‖z i - c‖ := by
  by_contra! h
  exact (Δ_lt_M_of_unit_disk hn h).ne hz.2

end Erdos1045
