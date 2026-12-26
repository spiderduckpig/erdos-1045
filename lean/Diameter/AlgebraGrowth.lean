module

public import Diameter.AlgebraGrouped

/-!
# Asymptotic degree of the selected determinant

For every positive integer k the degree is eventually bounded by
n^((2+1/k)n). The statement uses only natural powers and includes
an explicit threshold. The same bounds hold for a single number field
containing the value and every coordinate of an optimizer.
-/

@[expose] public section

namespace Erdos1045.Grouped

open Filter

theorem order_le (n t : ℕ) (ht : 0 < t) :
    Blocks.order n (n/t) ≤ 2*t*n + 5 := by
  let b := n/t
  have hdiv : n ≤ t*(b+1) := by
    have h1 := Nat.mod_lt n ht
    have h2 := Nat.mod_add_div n t
    dsimp [b]
    rw [Nat.mul_add, Nat.mul_one]
    omega
  have hn : 2 * n.choose 2 ≤ n*n := by
    rw [Nat.choose_two_right]
    have h := Nat.div_mul_le_self (n*(n-1)) 2
    have h' := Nat.mul_le_mul_left n (Nat.sub_le n 1)
    omega
  have hwidth : 2 * Blocks.width n b ≤ t*n + 2 := by
    apply le_of_mul_le_mul_right _ (show 0 < b+1 from Nat.succ_pos b)
    unfold Blocks.width
    have h := Nat.div_mul_le_self (n.choose 2 + b) (b+1)
    have h' := Nat.mul_le_mul_right n hdiv
    nlinarith
  have hb : b ≤ t*n := (Nat.div_le_self n t).trans (Nat.le_mul_of_pos_left n ht)
  change 2 * max (2 * Blocks.width n b) b + 1 ≤ _
  rw [mul_assoc]
  omega

theorem degreeBound_le (n t : ℕ) (ht : 0 < t) :
    degreeBound n ≤ (2*t*n+5)^(2*n+2*(n/t)+3) :=
  (degreeBound_le_blocks n (n/t) (Nat.div_le_self _ _)).trans
    (Nat.pow_le_pow_left (order_le n t ht) _)

private lemma exponent_le (n k t : ℕ) (ht : t = 8*k) (hk : 0 < k) (hn : t ≤ n) :
    (t+1)*(2*n+2*(n/t)+3)*k ≤ ((2*k+1)*n)*t := by
  have hb : t * (n/t) ≤ n := by
    rw [Nat.mul_comm]
    exact Nat.div_mul_le_self _ _
  have h8 := (Nat.mul_le_mul_right (n/t) (by omega : 8 ≤ t)).trans hb
  have haux : 2*n + 2*(t+1)*(n/t) + 3*(t+1) ≤ 8*n := by
    rw [mul_assoc, add_mul, one_mul]
    omega
  calc
    _ = 2*t*n*k + k * (2*n + 2*(t+1)*(n/t) + 3*(t+1)) := by ring
    _ ≤ 2*t*n*k + k * (8*n) := Nat.add_le_add_left (Nat.mul_le_mul_left k haux) _
    _ = _ := by rw [ht]; ring

/-- A fully explicit integer form of the upper bound n^((2+o(1))n). -/
theorem degreeBound_eventual_explicit (n k : ℕ) (hk : 0 < k)
    (hn : (16*k+5)^(8*k) ≤ n) :
    degreeBound n ^ k ≤ n ^ ((2*k+1)*n) := by
  let t := 8*k
  have ht : 0 < t := by unfold t; omega
  have hc : (2*t+5)^t ≤ n := by
    rw [show 2*t+5 = 16*k+5 by unfold t; omega]
    exact hn
  have htn : 2*t+5 ≤ n :=
    (Nat.le_self_pow (by omega : t ≠ 0) (2*t+5)).trans hc
  have hpow : (2*t*n+5)^t ≤ n^(t+1) := by
    calc
      _ ≤ ((2*t+5)*n)^t := Nat.pow_le_pow_left (by nlinarith) t
      _ = (2*t+5)^t * n^t := mul_pow _ _ _
      _ ≤ n * n^t := Nat.mul_le_mul_right _ hc
      _ = _ := by rw [pow_succ, mul_comm]
  apply le_of_pow_le_pow_left₀ ht.ne' (Nat.zero_le _)
  let s := 2*n+2*(n/t)+3
  calc
    _ ≤ (((2*t*n+5)^s)^k)^t :=
      Nat.pow_le_pow_left (Nat.pow_le_pow_left (degreeBound_le n t ht) k) t
    _ = ((2*t*n+5)^t)^(s*k) := by
      simp only [← pow_mul]
      congr 1
      ring
    _ ≤ (n^(t+1))^(s*k) := Nat.pow_le_pow_left hpow _
    _ ≤ _ := by
      rw [← pow_mul, ← pow_mul, ← mul_assoc]
      exact Nat.pow_le_pow_right (by omega) (exponent_le n k t rfl hk (by omega))

theorem degreeBound_eventually (k : ℕ) (hk : 0 < k) :
    ∀ᶠ n : ℕ in atTop, degreeBound n ^ k ≤ n ^ ((2*k+1)*n) :=
  (eventually_ge_atTop _).mono fun n hn => degreeBound_eventual_explicit n k hk hn

end Erdos1045.Grouped
