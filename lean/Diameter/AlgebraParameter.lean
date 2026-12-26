module

public import Diameter.AlgebraGroupedRows

/-!
# Degree in the deformation parameter

A stationary equation is quadratic in T and a readout equation is
affine in T. The determinant has degree at most twice its number of rows.
-/

@[expose] public section

noncomputable section

namespace Erdos1045.Elimination

open MvPolynomial

def TRowBound {σ : Type*} (r : MvPolynomial σ Params) (d : ℕ) : Prop :=
  ∀ m, (r.coeff m).natDegree ≤ d

namespace TRowBound

variable {σ : Type*} {r s : MvPolynomial σ Params} {d e : ℕ}

theorem mono (hr : TRowBound r d) (hle : d ≤ e) : TRowBound r e :=
  fun m => (hr m).trans hle

theorem add (hr : TRowBound r d) (hs : TRowBound s d) : TRowBound (r + s) d := by
  intro m
  change ((coeffAddMonoidHom m) (r + s)).natDegree ≤ d
  rw [map_add]
  exact (Polynomial.natDegree_add_le _ _).trans (max_le (hr m) (hs m))

theorem sub (hr : TRowBound r d) (hs : TRowBound s d) : TRowBound (r - s) d := by
  intro m
  rw [coeff_sub]
  exact (Polynomial.natDegree_sub_le _ _).trans (max_le (hr m) (hs m))

theorem mul (hr : TRowBound r d) (hs : TRowBound s e) : TRowBound (r * s) (d + e) := by
  classical
  intro m
  rw [coeff_mul]
  exact Polynomial.natDegree_sum_le_of_forall_le _ _ fun i _ =>
    Polynomial.natDegree_mul_le.trans (add_le_add (hr i.1) (hs i.2))

theorem sum {ι : Type*} {t : Finset ι} {f : ι → MvPolynomial σ Params}
    (h : ∀ i ∈ t, TRowBound (f i) d) : TRowBound (∑ i ∈ t, f i) d := by
  intro m
  rw [coeff_sum]
  exact Polynomial.natDegree_sum_le_of_forall_le _ _ fun i hi => h i hi m

theorem of_C {a : Params} (ha : a.natDegree ≤ d) : TRowBound (σ := σ) (C a) d := by
  classical
  intro m
  rw [coeff_C]
  split
  · exact ha
  · simp

theorem monicTerm (m : σ →₀ ℕ) : TRowBound (monomial m 1) 0 := by
  classical
  intro k
  rw [coeff_monomial]
  split <;> simp

theorem lifted (p : MvPolynomial σ ℚ) : TRowBound (MvPolynomial.map liftCoeff p) 0 := by
  intro m
  simp [coeff_map, liftCoeff]

lemma one_sub_T : (1 - T).natDegree ≤ 1 :=
  (Polynomial.natDegree_sub_le _ _).trans (by simp [T])

theorem of_critical [DecidableEq σ] (q : σ → MvPolynomial σ ℚ) (v : σ) (D : ℕ) (i : σ) :
    TRowBound (critical q v D i) 2 := by
  have ht : (T ^ 2).natDegree ≤ 2 := by simp [T]
  have hi : (if v = i then T else 0).natDegree ≤ 1 := by split <;> simp [T]
  rw [critical, X_pow_eq_monomial]
  exact ((of_C ht).mul (monicTerm _)).add
    ((of_C one_sub_T).mul (((lifted _).mono (by decide : 0 ≤ 1)).sub (of_C hi)))

theorem of_readout (p : MvPolynomial σ ℚ) : TRowBound (readout p) 1 := by
  have htz : (T - Z).natDegree ≤ 1 := (Polynomial.natDegree_sub_le _ _).trans
    (by simp [T, Z])
  rw [readout]
  exact (of_C htz).add ((of_C one_sub_T).mul (lifted _))

theorem of_canonRow [DecidableEq σ] [Fintype σ] (q : σ → MvPolynomial σ ℚ)
    (v : σ) (D : ℕ) (p : MvPolynomial σ ℚ) (m : σ →₀ ℕ) :
    TRowBound (canonRow q v D p m) 2 := by
  rw [canonRow]
  split
  · exact sum fun _ _ => (monicTerm _).mul (of_critical _ _ _ _)
  · exact ((monicTerm _).mul (of_readout _)).mono (by decide)

end TRowBound

theorem canonDet_tBound {σ : Type*} [Fintype σ] [DecidableEq σ]
    (q : σ → MvPolynomial σ ℚ) (v : σ) (D : ℕ) (p : MvPolynomial σ ℚ) :
    (canonDet q v D p).natDegree ≤ 2 * Fintype.card (simplex σ (truncation D p)) := by
  rw [canonDet, Matrix.det_apply']
  apply Polynomial.natDegree_sum_le_of_forall_le
  intro π _
  refine Polynomial.natDegree_mul_le.trans ?_
  rw [Polynomial.natDegree_intCast, zero_add]
  refine (Polynomial.natDegree_prod_le _ _).trans ?_
  calc
    _ ≤ ∑ _i : simplex σ (truncation D p), 2 := Finset.sum_le_sum fun i _ =>
      TRowBound.of_canonRow q v D p (π i).val i.val
    _ = _ := by rw [Finset.sum_const, Finset.card_univ, smul_eq_mul, mul_comm]

end Erdos1045.Elimination

namespace Erdos1045.Grouped

variable {n : ℕ}

theorem determinant_tDegree (p : Penalty.Poly n) :
    (matrix p).det.natDegree ≤ 2 * Fintype.card (indices p) :=
  Elimination.canonDet_tBound _ _ _ _

theorem determinant_zDegree (p : Penalty.Poly n) :
    Elimination.ZBound (matrix p).det (degreeBound n) := by
  rw [degreeBound_eq]
  exact Elimination.canonDet_zBound _ _ _ _

end Erdos1045.Grouped
