module

public import Diameter.AlgebraBlockRegion

/-!
# Single-determinant recovery with balanced blocks

The parameter b selects b+1 blocks. Both the degree and the size of the
matrix are explicit functions of the parameter. All polynomial observables
use the same maximizing tuple.
-/

@[expose] public section

noncomputable section

namespace Erdos1045.Blocks

open MvPolynomial Penalty Finset
open Elimination.Multi (project multi_recovery multiPoly multiPoly_degree multiPoly_ne_zero)

variable {n : ℕ}

theorem approach (n b : ℕ) (c : ℝ) (hc : c < M n) :
    ∃ x : Full n b → ℝ, project x ∈ region n b ∧ aeval x (energy n b) = 0 ∧
      c < x (Sum.inl (value n b)) := by
  obtain ⟨z, hz, hw, hc'⟩ := Barrier.strict_competitor n c hc
  obtain ⟨hv, hp, hf⟩ := (loss_zero_iff z).mp hz
  let y : Inner n b → ℝ := Sum.elim z (fun j => aeval z (part n j))
  let x : Full n b → ℝ := Sum.elim y (fun j => (aeval z (wall n j))⁻¹)
  have he : data y = z := rfl
  have hy : project x = y := rfl
  have hs : aeval y (storePart n b) = 0 := by
    rw [storePart_zero_iff, he]
    refine ⟨?_, hp, fun _ => rfl⟩
    change z none = ∏ j : Label b, aeval z (part n j)
    rw [← map_prod, product_parts, product_eval, hv]
  have hball := small_interior (y := y) hf (hs.trans_lt zero_lt_one)
  refine ⟨x, ⟨mem_of_mem_nhds hball, hf⟩, ?_, hc'⟩
  rw [energy_eval, hy, hs, zero_add]
  rw [← product_walls n b, map_prod, prod_ne_zero_iff] at hw
  apply sum_eq_zero
  intro j _
  change ((aeval z (wall n j))⁻¹ * aeval z (wall n j) - 1)^2 = 0
  rw [inv_mul_cancel₀ (hw j (mem_univ _)), sub_self, zero_pow (by decide : 2 ≠ 0)]

def dim (n b : ℕ) : ℕ := 2*n + 2*b + 3

theorem card_full (n b : ℕ) : Fintype.card (Full n b) = dim n b := by
  simp only [Full, Inner, Fintype.card_sum, card_index, Label, Fintype.card_fin]
  unfold dim
  omega

def degreeBound (n b : ℕ) : ℕ := order n b ^ dim n b

def readout (b : ℕ) (p : Poly n) : Polynomial ℚ :=
  multiPoly (energy n b) (value n b) (order n b) (rename Sum.inl p)

theorem readout_ne_zero (b : ℕ) (p : Poly n) : readout b p ≠ 0 :=
  multiPoly_ne_zero _ _ _ _

theorem readout_degree (b : ℕ) (p : Poly n) :
    (readout b p).natDegree ≤ degreeBound n b := by
  rw [degreeBound, ← card_full]
  change _ ≤ _ ^ Fintype.card (Inner n b ⊕ Label b)
  rw [Fintype.card_sum]
  exact multiPoly_degree _ _ _ _

theorem exists_recovery (n b : ℕ) :
    ∃ y : Index n → ℝ, loss y = 0 ∧ y none = M n ∧
      ∀ p : Poly n, Polynomial.aeval (aeval y p) (readout b p) = 0 := by
  have he : Even (order n b + 1) := ⟨max (2 * width n b) b + 1, by unfold order; omega⟩
  obtain ⟨y, hy, hs, hv, hp⟩ := multi_recovery (energy n b) (value n b) (order n b)
    he (by unfold order; omega) (energy_degree n b) energy_nonneg
    (region n b) (region_compact n b) (region_zero n b) region_interior
    (fun y => aeval y (storePart n b)) (Elimination.continuous_value _) storePart_nonneg
    (fun x _ => storePart_le_energy x) (M n)
    (fun _ h hf => value_le_M (loss_zero h.2 hf)) (approach n b)
  refine ⟨data y, loss_zero hy.2 hs, hv, fun p => ?_⟩
  have hf := hp (rename Sum.inl p)
  rw [aeval_rename] at hf
  exact hf

def lift (b : ℕ) (p : Poly n) : MvPolynomial (Full n b) ℚ :=
  rename Sum.inl (rename Sum.inl p)

def indices (b : ℕ) (p : Poly n) :=
  Elimination.simplex (Full n b) (Elimination.truncation (order n b) (lift b p))

def matrix (b : ℕ) (p : Poly n) :
    Matrix (indices b p) (indices b p) Elimination.Params :=
  Elimination.canonMatrix (Elimination.gradient (energy n b)) (Sum.inl (value n b))
    (order n b) (lift b p)

local instance (n b : ℕ) : DecidableEq (Full n b →₀ ℕ) := inferInstance

theorem readout_eq (b : ℕ) (p : Poly n) :
    readout b p = (matrix b p).det.trailingCoeff := rfl

theorem card_indices (b : ℕ) (p : Poly n) :
    Fintype.card (indices b p) =
      (dim n b * order n b + (lift b p).totalDegree).choose (dim n b) := by
  rw [indices, Elimination.simplex_card, Elimination.truncation, card_full]
  congr 1
  unfold order
  rw [Nat.add_sub_cancel]
  ring

theorem card_indices_linear (b : ℕ) (p : Poly n) (hp : p.totalDegree ≤ 1) :
    Fintype.card (indices b p) ≤
      (dim n b * order n b + 1).choose (dim n b) := by
  rw [card_indices]
  exact Nat.choose_le_choose _ (Nat.add_le_add_left
    ((totalDegree_rename_le _ _).trans ((totalDegree_rename_le _ _).trans hp)) _)

end Erdos1045.Blocks
