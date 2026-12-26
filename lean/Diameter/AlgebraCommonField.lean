module

public import Diameter.AlgebraFinal
public import Diameter.AlgebraGrouped

/-!
# A common number field for the entire geometry

In the positive gauge the diameter through the first vertex is real.
Taking products with its conjugate recovers both coordinates in the
field of a directly congruent configuration. Centering removes the
translation without extending this field.
-/

@[expose] public section

namespace Erdos1045.Word

open Finset
open scoped ComplexConjugate

variable {K : IntermediateField ℚ ℝ} {m n : ℕ}

private def InPlane (K : IntermediateField ℚ ℝ) (a : ℂ) : Prop :=
  a.re ∈ K ∧ a.im ∈ K

namespace InPlane

variable {a b : ℂ}

private theorem sub (ha : InPlane K a) (hb : InPlane K b) : InPlane K (a - b) := by
  rw [InPlane, Complex.sub_re, Complex.sub_im]
  exact ⟨K.sub_mem ha.1 hb.1, K.sub_mem ha.2 hb.2⟩

private theorem neg (ha : InPlane K a) : InPlane K (-a) := by
  rw [InPlane, Complex.neg_re, Complex.neg_im]
  exact ⟨K.neg_mem ha.1, K.neg_mem ha.2⟩

private theorem mul_conj (ha : InPlane K a) (hb : InPlane K b) :
    InPlane K (a * conj b) := by
  rw [InPlane, Complex.mul_re, Complex.mul_im, Complex.conj_re, Complex.conj_im]
  exact ⟨K.sub_mem (K.mul_mem ha.1 hb.1) (K.mul_mem ha.2 (K.neg_mem hb.2)),
    K.add_mem (K.mul_mem ha.1 (K.neg_mem hb.2)) (K.mul_mem ha.2 hb.1)⟩

private theorem cancel_nat (hn : 0 < n) (ha : InPlane K (a * (n : ℂ))) : InPlane K a := by
  have hn' : (n : ℝ) ≠ 0 := (Nat.cast_pos.mpr hn).ne'
  simp only [InPlane, Complex.mul_re, Complex.mul_im, Complex.natCast_re, Complex.natCast_im,
    mul_zero, zero_add, sub_zero] at ha
  have hr := K.div_mem ha.1 (K.natCast_mem n)
  have hi := K.div_mem ha.2 (K.natCast_mem n)
  rw [mul_div_cancel_right₀ _ hn'] at hr hi
  exact ⟨hr, hi⟩

private theorem cancel_diameter (ha : InPlane K (a*b)) (hb : b = 2 ∨ b = -2) : InPlane K a := by
  apply cancel_nat (n := 2) (by decide)
  rcases hb with rfl | rfl
  · simpa using ha
  · simpa using ha.neg

private theorem center {z : Fin n → ℂ} (hn : 0 < n)
    (hs : ∑ i, z i = 0) (hz : ∀ i j, InPlane K (z i - z j)) (i : Fin n) :
    InPlane K (z i) := by
  apply cancel_nat hn
  have he : (∑ j, (z i - z j)) = z i * (n : ℂ) := by
    rw [sum_sub_distrib, hs, sub_zero, sum_const, card_univ, Fintype.card_fin,
      nsmul_eq_mul, mul_comm]
  rw [← he, InPlane, Complex.re_sum, Complex.im_sum]
  exact ⟨K.sum_mem fun j _ => (hz i j).1, K.sum_mem fun j _ => (hz i j).2⟩

end InPlane

variable [NeZero m] {z x : Fin (2*m) → ℂ}

theorem Description.axis_diameter (d : Description z) :
    z 0 - z (half m) = 2 ∨ z 0 - z (half m) = -2 := by
  have hr : conj (z 0 - z (half m)) = z 0 - z (half m) := by
    rw [map_sub, ← d.reversal, ← d.reversal, neg_zero, neg_half]
  have hd := d.realization.contacts.opposite 0
  rw [zero_add] at hd
  apply sq_eq_sq_iff_eq_or_eq_neg.mp
  rw [pow_two]
  have he := Complex.mul_conj' (z 0 - z (half m))
  rw [hr, hd] at he
  simpa using he

/-- No field extension is required to recover the coordinates in the
positive gauge, even when the initial orientation is arbitrary. -/
theorem Description.coords_in (d : Description z) (hx : Optimal x)
    (hc : ∀ i, (x i).re ∈ K ∧ (x i).im ∈ K) (i) :
    (z i).re ∈ K ∧ (z i).im ∈ K := by
  obtain ⟨e, a, u, hu, he⟩ := (d.direct_iff x).mp hx
  refine InPlane.center (K := K) (NeZero.pos _) d.realization.gauge.1 ?_ i
  intro j k
  have h₁ := InPlane.sub (K := K) (a := x (e j)) (b := x (e k)) (hc _) (hc _)
  have h₂ := InPlane.sub (K := K) (a := x (e 0)) (b := x (e (half m))) (hc _) (hc _)
  have h := h₁.mul_conj h₂
  have hu' : u * conj u = 1 := by rw [Complex.mul_conj', hu]; simp
  rw [he, he, he, he, add_sub_add_left_eq_sub, add_sub_add_left_eq_sub, ← mul_sub, ← mul_sub,
    map_mul, map_sub, ← d.reversal, ← d.reversal, neg_zero, neg_half, mul_mul_mul_comm,
    hu', one_mul] at h
  exact h.cancel_diameter d.axis_diameter

/-- One field contains both canonical coordinates, the maximum, and
every squared distance of every optimal configuration. -/
theorem Description.commonField (d : Description z) :
    ∃ K : IntermediateField ℚ ℝ, FiniteDimensional ℚ K ∧
      Module.finrank ℚ K ≤ Grouped.degreeBound (2*m) ∧ M (2*m) ∈ K ∧
      (∀ i, (z i).re ∈ K ∧ (z i).im ∈ K) ∧
      ∀ ⦃y : Fin (2*m) → ℂ⦄, Optimal y → ∀ i j, ‖y i - y j‖ ^ 2 ∈ K := by
  obtain ⟨x, K, hx, hfin, hdeg, hv, hc, hd⟩ := Grouped.exists_optimal_numberField (2*m)
  refine ⟨K, hfin, hdeg, hv, d.coords_in hx hc, ?_⟩
  intro y hy i j
  obtain ⟨e, he⟩ := d.congruent hx hy
  rw [he.sameDistances i j]
  exact hd _ _

theorem commonField_large (hn : 128 ≤ 2*m) :
    ∃ (z : Fin (2*m) → ℂ) (K : IntermediateField ℚ ℝ),
      Description z ∧ FiniteDimensional ℚ K ∧
      Module.finrank ℚ K ≤ Grouped.degreeBound (2*m) ∧ M (2*m) ∈ K ∧
      (∀ i, (z i).re ∈ K ∧ (z i).im ∈ K) ∧
      ∀ ⦃y : Fin (2*m) → ℂ⦄, Optimal y → ∀ i j, ‖y i - y j‖ ^ 2 ∈ K := by
  obtain ⟨z, d, _⟩ := description_large hn
  obtain ⟨K, h⟩ := d.commonField
  exact ⟨z, K, d, h⟩

end Erdos1045.Word
