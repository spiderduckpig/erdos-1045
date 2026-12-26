module

public import Diameter.AlgebraBlocks

/-!
# A low-degree energy from block products

For each block introduce two new coordinates. One represents the product
of squared distances and remains bounded. The second is the reciprocal
of the product of residuals and can diverge. An energy smaller than one
excludes every diameter contact.
-/

@[expose] public section

noncomputable section

namespace Erdos1045.Blocks

open MvPolynomial Penalty Finset
open Elimination.Multi (project)

variable {n b : ℕ}

abbrev Inner (n b : ℕ) := Index n ⊕ Label b
abbrev Full (n b : ℕ) := Inner n b ⊕ Label b

def data (y : Inner n b → ℝ) : Index n → ℝ := y ∘ Sum.inl

def value (n b : ℕ) : Inner n b := Sum.inl none

def storePart (n b : ℕ) : MvPolynomial (Inner n b) ℚ :=
  (X (value n b) - ∏ j : Label b, X (Sum.inr j)) ^ 2 + rename Sum.inl (pin n) +
    ∑ j : Label b, (X (Sum.inr j) - rename Sum.inl (part n j)) ^ 2

def energy (n b : ℕ) : MvPolynomial (Full n b) ℚ :=
  rename Sum.inl (storePart n b) +
    ∑ j : Label b, (X (Sum.inr j) *
      rename (Sum.inl ∘ Sum.inl) (wall n j) - C 1) ^ 2

def order (n b : ℕ) := 2 * max (2 * width n b) b + 1

lemma storePart_degree (n b : ℕ) : (storePart n b).totalDegree ≤ order n b + 1 := by
  unfold storePart order
  refine (totalDegree_add _ _).trans (max_le ?_ (totalDegree_finsetSum_le ?_))
  · refine (totalDegree_add _ _).trans (max_le ?_ ((totalDegree_rename_le _ _).trans
        ((pin_degree n).trans (by omega))))
    refine (totalDegree_pow _ _).trans ?_
    apply (Nat.mul_le_mul_left 2 (totalDegree_sub _ _)).trans
    rw [totalDegree_X]
    refine (Nat.mul_le_mul_left 2 (max_le_max_left 1 (totalDegree_finsetProd _ _))).trans ?_
    simp only [totalDegree_X, sum_const, card_univ, Label, Fintype.card_fin, smul_eq_mul,
      mul_one]
    omega
  · intro j _
    refine (totalDegree_pow _ _).trans ?_
    apply (Nat.mul_le_mul_left 2 (totalDegree_sub _ _)).trans
    rw [totalDegree_X]
    have h := (totalDegree_rename_le (Sum.inl (β := Label b)) _).trans (part_degree n j)
    omega

lemma energy_degree (n b : ℕ) : (energy n b).totalDegree ≤ order n b + 1 := by
  unfold energy
  refine (totalDegree_add _ _).trans (max_le
    ((totalDegree_rename_le _ _).trans (storePart_degree n b)) (totalDegree_finsetSum_le ?_))
  intro j _
  refine (totalDegree_pow _ _).trans ?_
  apply (Nat.mul_le_mul_left 2 (totalDegree_sub_C_le _ _)).trans
  apply (Nat.mul_le_mul_left 2 (totalDegree_mul _ _)).trans
  rw [totalDegree_X]
  have h := (totalDegree_rename_le
    ((Sum.inl ∘ Sum.inl) : Index n → Full n b) _).trans (wall_degree n j)
  unfold order
  omega

theorem storePart_eval (y : Inner n b → ℝ) :
    aeval y (storePart n b) =
      (y (value n b) - ∏ j : Label b, y (Sum.inr j)) ^ 2 +
      (∑ i ∈ anchors n, ‖points (data y) i‖ ^ 2) +
      ∑ j : Label b, (y (Sum.inr j) - aeval (data y) (part n j)) ^ 2 := by
  simp only [storePart, map_add, map_sub, map_pow, map_prod, map_sum, aeval_X,
    aeval_rename, pin_eval, data]

def wallTerm (x : Full n b → ℝ) (j : Label b) :=
  x (Sum.inr j) * aeval (data (project x)) (wall n j) - 1

theorem energy_eval (x : Full n b → ℝ) :
    aeval x (energy n b) = aeval (project x) (storePart n b) +
      ∑ j : Label b, wallTerm x j ^ 2 := by
  simp [energy, wallTerm, project, data, aeval_rename, Function.comp_assoc]

theorem storePart_nonneg (y : Inner n b → ℝ) : 0 ≤ aeval y (storePart n b) := by
  rw [storePart_eval]
  exact add_nonneg (add_nonneg (sq_nonneg _) (sum_nonneg fun _ _ => sq_nonneg _))
    (sum_nonneg fun _ _ => sq_nonneg _)

lemma storePart_le_energy (x : Full n b → ℝ) :
    aeval (project x) (storePart n b) ≤ aeval x (energy n b) := by
  rw [energy_eval]
  exact le_add_of_nonneg_right (sum_nonneg fun _ _ => sq_nonneg _)

theorem energy_nonneg (x : Full n b → ℝ) : 0 ≤ aeval x (energy n b) :=
  (storePart_nonneg _).trans (storePart_le_energy x)

lemma residual_nonzero (x : Full n b → ℝ) (hx : aeval x (energy n b) < 1) :
    aeval (data (project x)) (Barrier.boundary n) ≠ 0 := by
  rw [← product_walls n b, map_prod, prod_ne_zero_iff]
  intro j _ he
  have hs := single_le_sum (f := fun i => wallTerm x i ^ 2) (fun i _ => sq_nonneg _)
    (mem_univ j)
  have heq : wallTerm x j = -1 := by simp [wallTerm, he]
  rw [heq] at hs
  rw [energy_eval] at hx
  linarith [storePart_nonneg (project x)]

lemma storePart_zero_iff (y : Inner n b → ℝ) :
    aeval y (storePart n b) = 0 ↔
      y (value n b) = ∏ j : Label b, y (Sum.inr j) ∧
      (∀ i : Fin n, i.val = 0 → points (data y) i = 0) ∧
      ∀ j : Label b, y (Sum.inr j) = aeval (data y) (part n j) := by
  rw [storePart_eval, add_eq_zero_iff_of_nonneg
      (add_nonneg (sq_nonneg _) (sum_nonneg fun _ _ => sq_nonneg _))
      (sum_nonneg fun _ _ => sq_nonneg _),
    add_eq_zero_iff_of_nonneg (sq_nonneg _) (sum_nonneg fun _ _ => sq_nonneg _),
    sum_sq_eq_zero_iff, sum_sq_eq_zero_iff]
  simp [anchors, sub_eq_zero, and_assoc]

lemma loss_zero {y : Inner n b → ℝ} (hf : Feasible (points (data y)))
    (h : aeval y (storePart n b) = 0) : loss (data y) = 0 := by
  obtain ⟨hv, hpin, he⟩ := (storePart_zero_iff y).mp h
  refine (loss_zero_iff _).mpr ⟨?_, hpin, hf⟩
  change y (value n b) = _
  rw [hv, ← product_eval, ← product_parts n b, map_prod]
  exact prod_congr rfl fun j _ => he j

end Erdos1045.Blocks
