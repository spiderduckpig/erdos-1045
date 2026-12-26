module

public import Diameter.AlgebraBlockValue
public import Diameter.AlgebraField

/-!
# Selecting the number of products by integer arithmetic

Index zero is the direct construction. Index b+1 is the construction
with b+1 balanced blocks. Minimize the proved degree bound, retaining
the earlier index on ties. The choice is independent of all roots,
configurations and observables.
-/

@[expose] public section

namespace Erdos1045

namespace Grouped

open MvPolynomial Penalty

variable {n : ℕ}

def cost (n : ℕ) : ℕ → ℕ
  | 0 => Barrier.order n ^ (2*n+2)
  | b+1 => Blocks.degreeBound n b

def best (n : ℕ) : ℕ → ℕ
  | 0 => 0
  | m+1 =>
    let i := best n m
    if cost n i ≤ cost n (m+1) then i else m+1

def index (n : ℕ) := best n (n+1)

def degreeBound (n : ℕ) := cost n (index n)

theorem best_le (n m i : ℕ) (hi : i ≤ m) : cost n (best n m) ≤ cost n i := by
  induction m with
  | zero =>
    rw [Nat.eq_zero_of_le_zero hi, best]
  | succ m ih =>
    rw [best]
    split
    next h =>
      rcases hi.eq_or_lt with rfl | h'
      · exact h
      · exact ih (Nat.le_of_lt_succ h')
    next h =>
      rcases hi.eq_or_lt with rfl | h'
      · exact le_rfl
      · exact (le_of_not_ge h).trans (ih (Nat.le_of_lt_succ h'))

theorem degreeBound_pos (n : ℕ) : 0 < degreeBound n := by
  unfold degreeBound
  cases index n with
  | zero => rw [cost]; unfold Barrier.order; positivity
  | succ b => rw [cost]; unfold Blocks.degreeBound Blocks.order; positivity

theorem degreeBound_le_direct (n : ℕ) :
    degreeBound n ≤ (2*(n*(n-1))+1)^(2*n+2) :=
  best_le n (n+1) 0 (Nat.zero_le _)

theorem degreeBound_le_blocks (n b : ℕ) (hb : b ≤ n) :
    degreeBound n ≤ (2 * max (2 * ((n.choose 2 + b) / (b+1))) b + 1) ^ (2*n+2*b+3) :=
  best_le n (n+1) (b+1) (Nat.succ_le_succ hb)

noncomputable section

def atIndex : ℕ → Poly n → Polynomial ℚ
  | 0 => Barrier.readout
  | b+1 => Blocks.readout b

def readout (p : Poly n) : Polynomial ℚ := atIndex (index n) p

theorem readout_ne_zero (p : Poly n) : readout p ≠ 0 := by
  unfold readout
  cases index n with
  | zero => exact Barrier.readout_ne_zero p
  | succ b => exact Blocks.readout_ne_zero b p

theorem readout_degree (p : Poly n) : (readout p).natDegree ≤ degreeBound n := by
  unfold readout degreeBound
  cases index n with
  | zero => exact Barrier.readout_degree p
  | succ b => exact Blocks.readout_degree b p

theorem exists_recovery (n : ℕ) :
    ∃ y : Index n → ℝ, loss y = 0 ∧ y none = M n ∧
      ∀ p : Poly n, Polynomial.aeval (aeval y p) (readout p) = 0 := by
  unfold readout
  cases index n with
  | zero => exact Barrier.exists_recovery n
  | succ b => exact Blocks.exists_recovery n b

theorem exists_optimal_numberField (n : ℕ) :
    ∃ (z : Fin n → ℂ) (K : IntermediateField ℚ ℝ),
      Optimal z ∧ FiniteDimensional ℚ K ∧ Module.finrank ℚ K ≤ degreeBound n ∧
      M n ∈ K ∧ (∀ i, (z i).re ∈ K ∧ (z i).im ∈ K) ∧
      ∀ i j, ‖z i - z j‖ ^ 2 ∈ K := by
  obtain ⟨x, hx, hv, hall⟩ := exists_recovery n
  obtain ⟨K, hfin, hdeg, hK⟩ := Elimination.field_of_observables x (degreeBound n)
    fun p => ⟨readout p, readout_ne_zero p, hall p, readout_degree p⟩
  have hp (i : Fin n) : (points x i).re ∈ K ∧ (points x i).im ∈ K :=
    ⟨hK (some (i, false)), hK (some (i, true))⟩
  refine ⟨points x, K, optimal_of_recovery hx hv, hfin, hdeg, hv ▸ hK none, hp, ?_⟩
  intro i j
  rw [Complex.sq_norm, Complex.normSq_apply, Complex.sub_re, Complex.sub_im]
  have h₁ := K.sub_mem (hp i).1 (hp j).1
  have h₂ := K.sub_mem (hp i).2 (hp j).2
  exact K.add_mem (K.mul_mem h₁ h₁) (K.mul_mem h₂ h₂)

end

end Grouped

noncomputable def groupedValuePoly (n : ℕ) : Polynomial ℚ :=
  Grouped.readout (n := n) (MvPolynomial.X none)

theorem groupedValuePoly_ne_zero (n : ℕ) : groupedValuePoly n ≠ 0 :=
  Grouped.readout_ne_zero _

theorem groupedValuePoly_degree (n : ℕ) :
    (groupedValuePoly n).natDegree ≤ Grouped.degreeBound n :=
  Grouped.readout_degree _

theorem groupedValuePoly_aeval (n : ℕ) :
    Polynomial.aeval (M n) (groupedValuePoly n) = 0 := by
  obtain ⟨y, _, hv, hy⟩ := Grouped.exists_recovery n
  simpa only [MvPolynomial.aeval_X, hv, groupedValuePoly] using hy (MvPolynomial.X none)

theorem groupedValuePoly_eval₂ (n : ℕ) :
    (groupedValuePoly n).eval₂ (algebraMap ℚ ℝ) (M n) = 0 := by
  rw [← Polynomial.aeval_def]
  exact groupedValuePoly_aeval n

theorem grouped_minpoly_degree (n : ℕ) :
    (minpoly ℚ (M n)).natDegree ≤ Grouped.degreeBound n :=
  (Polynomial.natDegree_le_of_dvd (minpoly.dvd ℚ _ (groupedValuePoly_aeval n))
    (groupedValuePoly_ne_zero n)).trans (groupedValuePoly_degree n)

end Erdos1045
