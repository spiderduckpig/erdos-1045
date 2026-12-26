module

public import Diameter.AlgebraParameter
public import Mathlib.LinearAlgebra.Lagrange

/-!
# Rational reconstruction of the deformation determinant

Evaluate the coefficient matrix at the integer nodes 0,…,2r and
0,…,d, where r is the number of rows and d is the univariate degree
bound. Ordinary determinants over the rationals suffice. Interpolate
in T, then interpolate each resulting coefficient in Z.
-/

@[expose] public section

noncomputable section

namespace Erdos1045.Elimination

open Polynomial Finset

/-- Lagrange interpolation at consecutive integer nodes. -/
def interpolate (d : ℕ) (u : ℕ → ℚ) : Polynomial ℚ :=
  Lagrange.interpolate (range (d+1)) (fun i : ℕ => (i : ℚ)) u

lemma eq_interpolate {p : Polynomial ℚ} {d : ℕ} (hp : p.natDegree ≤ d) :
    p = interpolate d (fun i => p.eval (i : ℚ)) := by
  refine Lagrange.eq_interpolate (fun i _ j _ h => ?_) ?_
  · exact_mod_cast h
  · rw [card_range]
    apply degree_le_natDegree.trans_lt
    exact_mod_cast Nat.lt_succ_of_le hp

/-- Evaluate at T=i and Z=j. -/
def node (i j : ℕ) : Params →+* ℚ :=
  (evalRingHom (i : ℚ)).comp (mapRingHom (evalRingHom (j : ℚ)))

def reconstruct (m d : ℕ) (values : ℕ → ℕ → ℚ) : Params :=
  ∑ k ∈ range (m+1), Polynomial.monomial k
    (interpolate d (fun j => (interpolate m (fun i => values i j)).coeff k))

theorem reconstruct_eq {p : Params} {m d : ℕ} (ht : p.natDegree ≤ m) (hz : ZBound p d) :
    reconstruct m d (fun i j => node i j p) = p := by
  have hcol (j : ℕ) :
      interpolate m (fun i => node i j p) = p.map (evalRingHom (j : ℚ)) :=
    (eq_interpolate (natDegree_map_le.trans ht)).symm
  refine Eq.trans ?_ (p.as_sum_range' (m+1) (Nat.lt_succ_of_le ht)).symm
  unfold reconstruct
  apply sum_congr rfl
  intro k _
  congr 1
  simp_rw [hcol, coeff_map]
  exact (eq_interpolate (hz k)).symm

/-- One sample is a determinant over ℚ. -/
def sample {ι : Type*} [Fintype ι] [DecidableEq ι] (A : Matrix ι ι Params)
    (i j : ℕ) : ℚ := (A.map (node i j)).det

theorem reconstruct_det {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι Params) {m d : ℕ} (ht : A.det.natDegree ≤ m) (hz : ZBound A.det d) :
    reconstruct m d (sample A) = A.det := by
  have hs : sample A = fun i j => node i j A.det := by
    funext i j
    exact ((node i j).map_det A).symm
  rw [hs]
  exact reconstruct_eq ht hz

end Erdos1045.Elimination

namespace Erdos1045.Grouped

open Elimination (sample reconstruct reconstruct_det)

variable {n : ℕ}

theorem determinant_interpolate (p : Penalty.Poly n) :
    (matrix p).det =
      reconstruct (2 * Fintype.card (indices p)) (degreeBound n) (sample (matrix p)) :=
  (reconstruct_det (matrix p) (determinant_tDegree p) (determinant_zDegree p)).symm

/-- This presentation uses only rational matrix determinants and interpolation. -/
theorem readout_interpolate (p : Penalty.Poly n) :
    readout p =
      (reconstruct (2 * Fintype.card (indices p)) (degreeBound n)
        (sample (matrix p))).trailingCoeff := by
  rw [readout_eq, ← determinant_interpolate]

theorem readout_interpolate_linear (p : Penalty.Poly n) (hp : p.totalDegree ≤ 1) :
    readout p =
      (reconstruct (2 * rowBound n) (degreeBound n) (sample (matrix p))).trailingCoeff := by
  have ht := (determinant_tDegree p).trans (Nat.mul_le_mul_left 2 (card_indices_linear p hp))
  rw [readout_eq, reconstruct_det (matrix p) ht (determinant_zDegree p)]

end Erdos1045.Grouped
