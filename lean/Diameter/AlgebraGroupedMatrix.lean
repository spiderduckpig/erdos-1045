module

public import Diameter.AlgebraRows

/-!
# The selected matrix

The choice between the direct system and any of the block systems
is made before forming the determinant. The matrix order bound is
uniform over all linear readouts.
-/

@[expose] public section

noncomputable section

namespace Erdos1045.Grouped

open Penalty MvPolynomial
open Elimination (simplex truncation canonMatrix gradient Params)

variable {n : ℕ}

/-- Data for a single elimination matrix. -/
structure System (n : ℕ) where
  σ : Type
  [fin : Fintype σ]
  [dec : DecidableEq σ]
  g : MvPolynomial σ ℚ
  v : σ
  D : ℕ
  lift : Poly n → MvPolynomial σ ℚ

attribute [instance] System.fin System.dec

def system (n : ℕ) : ℕ → System n
  | 0 =>
    { σ := Option (Index n)
      g := Barrier.energy n
      v := some none
      D := Barrier.order n
      lift := fun p => rename some p }
  | b+1 =>
    { σ := Blocks.Full n b
      g := Blocks.energy n b
      v := Sum.inl (Blocks.value n b)
      D := Blocks.order n b
      lift := Blocks.lift b }

def chosen (n : ℕ) := system n (index n)

def indices (p : Poly n) :=
  simplex (chosen n).σ (truncation (chosen n).D ((chosen n).lift p))

def matrix (p : Poly n) : Matrix (indices p) (indices p) Params :=
  canonMatrix (gradient (chosen n).g) (chosen n).v (chosen n).D ((chosen n).lift p)

theorem readout_eq (p : Poly n) : readout p = (matrix p).det.trailingCoeff := by
  unfold matrix indices chosen readout
  cases index n <;> rfl

theorem best_index_le (n m : ℕ) : best n m ≤ m := by
  induction m with
  | zero => rw [best]
  | succ m ih =>
    rw [best]
    split
    · exact Nat.le_succ_of_le ih
    · exact le_rfl

theorem dimension_le (n : ℕ) : Fintype.card (chosen n).σ ≤ 4*n+3 := by
  have h : index n ≤ n + 1 := best_index_le n (n+1)
  unfold chosen
  cases he : index n with
  | zero =>
    change Fintype.card (Option (Index n)) ≤ _
    rw [Fintype.card_option, card_index]
    omega
  | succ b =>
    change Fintype.card (Blocks.Full n b) ≤ _
    rw [Blocks.card_full, Blocks.dim]
    omega

theorem order_pos (n : ℕ) : 0 < (chosen n).D := by
  unfold chosen
  cases index n with
  | zero => exact Nat.succ_pos _
  | succ b => exact Nat.succ_pos _

theorem lift_degree (p : Poly n) : ((chosen n).lift p).totalDegree ≤ p.totalDegree := by
  unfold chosen
  cases index n with
  | zero => exact totalDegree_rename_le _ _
  | succ b =>
    change (Blocks.lift b p).totalDegree ≤ _
    exact (totalDegree_rename_le _ _).trans (totalDegree_rename_le _ _)

theorem degreeBound_eq (n : ℕ) :
    degreeBound n = (chosen n).D ^ Fintype.card (chosen n).σ := by
  unfold degreeBound chosen
  cases index n with
  | zero =>
    change Barrier.order n ^ (2*n+2) = Barrier.order n ^ Fintype.card (Option (Index n))
    rw [Fintype.card_option, card_index]
  | succ b =>
    change Blocks.order n b ^ Blocks.dim n b =
      Blocks.order n b ^ Fintype.card (Blocks.Full n b)
    rw [Blocks.card_full]

theorem card_indices (p : Poly n) :
    Fintype.card (indices p) = (Fintype.card (chosen n).σ * (chosen n).D +
      ((chosen n).lift p).totalDegree).choose (Fintype.card (chosen n).σ) := by
  rw [indices, Elimination.simplex_card, truncation]
  congr 1
  have h := order_pos n
  generalize (chosen n).D = d at *
  cases d with
  | zero => omega
  | succ d => rw [Nat.succ_sub_one]; ring

def rowBound (n : ℕ) := 4^(4*n+3) * degreeBound n

theorem card_indices_linear (p : Poly n) (hp : p.totalDegree ≤ 1) :
    Fintype.card (indices p) ≤ rowBound n := by
  refine (Elimination.rows_linear_le _ (order_pos n) (chosen n).v _
    ((lift_degree p).trans hp)).trans ?_
  rw [rowBound, degreeBound_eq]
  exact Nat.mul_le_mul_right _ (Nat.pow_le_pow_right (by decide) (dimension_le n))

end Erdos1045.Grouped
