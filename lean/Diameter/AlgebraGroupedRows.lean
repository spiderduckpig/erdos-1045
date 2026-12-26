module

public import Diameter.AlgebraGroupedMatrix

/-!
# Asymptotic matrix order

A uniform row bound has the same leading exponent as the bound on
the univariate degree. This counts rows and does not estimate bit costs.
-/

@[expose] public section

namespace Erdos1045.Grouped

open Filter

theorem rowBound_eventual_explicit (n k : ℕ) (hk : 0 < k)
    (hn : (32*k+5)^(16*k) ≤ n) :
    rowBound n ^ k ≤ n ^ ((2*k+1)*n) := by
  have hg : degreeBound n ^ (2*k) ≤ n ^ ((2*(2*k)+1)*n) := by
    apply degreeBound_eventual_explicit n (2*k) (by omega)
    rwa [show 16*(2*k)+5 = 32*k+5 by omega, show 8*(2*k) = 16*k by omega]
  have h4 : 4^(14*k) ≤ n := by
    refine le_trans ?_ hn
    exact (Nat.pow_le_pow_left (by omega : 4 ≤ 32*k+5) _).trans
      (Nat.pow_le_pow_right (by omega) (by omega))
  have hn1 : 1 ≤ n := (by positivity : 0 < (4:ℕ)^(14*k)).trans_le h4
  have hf : (4^(4*n+3))^(2*k) ≤ n^n := by
    refine le_trans ?_ (Nat.pow_le_pow_left h4 n)
    rw [← pow_mul, ← pow_mul]
    exact Nat.pow_le_pow_right (by decide) (by nlinarith)
  apply le_of_pow_le_pow_left₀ (by decide : 2 ≠ 0) (Nat.zero_le _)
  rw [← pow_mul, mul_comm k 2, rowBound, mul_pow]
  refine (Nat.mul_le_mul hf hg).trans ?_
  rw [← pow_add, ← pow_mul]
  exact le_of_eq (by congr 1; ring)

theorem rowBound_eventually (k : ℕ) (hk : 0 < k) :
    ∀ᶠ n : ℕ in atTop, rowBound n ^ k ≤ n ^ ((2*k+1)*n) :=
  (eventually_ge_atTop _).mono fun n hn => rowBound_eventual_explicit n k hk hn

theorem linear_rows_eventually (k : ℕ) (hk : 0 < k) :
    ∀ᶠ n : ℕ in atTop, ∀ p : Penalty.Poly n, p.totalDegree ≤ 1 →
      Fintype.card (indices p) ^ k ≤ n ^ ((2*k+1)*n) := by
  filter_upwards [rowBound_eventually k hk] with n hn p hp
  exact (Nat.pow_le_pow_left (card_indices_linear p hp) k).trans hn

end Erdos1045.Grouped
