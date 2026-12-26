module

public import Diameter.Defs
public import Diameter.EvenDisk
public import Diameter.Regular

/-!
# Strict improvement over the unit regular polygon
-/

@[expose] public section

open Filter Topology

namespace Erdos1045

/-- The ordered product of the regular polygon of circumradius one is strictly
smaller than the diameter-two optimum, in either parity. -/
theorem pow_self_lt_M (n : ℕ) (hn : 3 ≤ n) : (n : ℝ) ^ n < M n := by
  rw [← Δ_regular n]
  exact Δ_lt_M_of_unit_disk (c := 0) hn fun i => by
    rw [sub_zero, norm_regular]

/-- The threshold of three for the strict baseline bound is sharp. -/
theorem pow_self_lt_M_iff (n : ℕ) : (n : ℝ) ^ n < M n ↔ 3 ≤ n := by
  refine ⟨fun h => ?_, pow_self_lt_M n⟩
  have hlt := h.trans_le (M_le_two_pow n)
  by_contra hn
  have hm : n = 0 ∨ n = 1 ∨ n = 2 := by omega
  rcases hm with rfl | rfl | rfl <;> norm_num at hlt

/-- Every neighborhood of the regular polygon of even order at least four contains
a strictly better configuration with the same diameter pairs and diameter vectors.
In particular every vertex still belongs to a diameter pair. -/
theorem frequently_improvement_regular_even (n : ℕ) (hn : 4 ≤ n) (heven : Even n) :
    ∃ᶠ w in 𝓝 (regular n), Feasible w ∧ (n : ℝ) ^ n < Δ w ∧
      (∀ i, ∃ j, ‖w i - w j‖ = 2) ∧
      ∀ i j, (‖regular n i - regular n j‖ = 2 ∨ ‖w i - w j‖ = 2) →
        w i - w j = regular n i - regular n j := by
  let z := regular n
  let w (t : ℂ) (i : Fin n) := z i + t * z i ^ 2
  have hw : Tendsto w (𝓝 0) (𝓝 z) := by
    have h0 : w 0 = z := by funext i; simp [w]
    rw [← h0]
    exact (show Continuous w by unfold w; fun_prop).tendsto 0
  have hdisk (i : Fin n) : ‖z i - 0‖ ≤ 1 := by rw [sub_zero, norm_regular]
  have hgt : ∃ᶠ t in 𝓝 (0 : ℂ), Feasible (w t) ∧ Δ z < Δ (w t) := by
    simpa only [w, z, sub_zero] using
      frequently_improvement_of_unit_disk (by omega) (regular_injective n) hdisk
  have hstay (t : ℂ) (i j : Fin n) (hd : ‖z i - z j‖ = 2) :
      w t i - w t j = z i - z j := by
    have he := antipodes_of_unit_disk (hdisk i) (hdisk j) hd
    simp only [sub_zero] at he
    simp only [w, he, neg_sq, add_sub_add_right_eq_sub]
  have hnew : ∀ᶠ t in 𝓝 (0 : ℂ), ∀ i j, ‖w t i - w t j‖ = 2 → ‖z i - z j‖ = 2 := by
    refine eventually_all.mpr fun i => eventually_all.mpr fun j => ?_
    by_cases h : ‖z i - z j‖ = 2
    · exact Eventually.of_forall fun _ _ => h
    · have hi := (tendsto_pi_nhds.mp hw) i
      have hj := (tendsto_pi_nhds.mp hw) j
      exact ((hi.sub hj).norm.eventually_ne h).mono fun _ ht he => (ht he).elim
  apply hw.frequently
  refine (hnew.and_frequently hgt).mono fun t ht => ⟨ht.2.1, ?_, ?_, ?_⟩
  · rw [← Δ_regular n]
    exact ht.2.2
  · intro i
    obtain ⟨j, hj⟩ := regular_diameter_even heven i
    exact ⟨j, by rw [hstay t i j hj]; exact hj⟩
  · intro i j hij
    exact hstay t i j (hij.elim id (ht.1 i j))

/-- For every even order at least four the regular polygon is not optimal. -/
theorem erdos_1045.variants.even (n : ℕ) (hn : 4 ≤ n) (heven : Even n) :
    (n : ℝ) ^ n < M n := by
  obtain ⟨w, hw, hgt, _⟩ := (frequently_improvement_regular_even n hn heven).exists
  exact hgt.trans_le (Δ_le_M hw)

/-- Translations, rotations, arbitrary scalings and relabelings of the regular
even polygon all fall strictly short of the optimum whenever feasible. -/
theorem Δ_lt_M_of_even_regular_similarity {n : ℕ} (hn : 4 ≤ n) (heven : Even n)
    (a b : ℂ) (σ : Equiv.Perm (Fin n))
    (hf : Feasible (fun i => a * regular n (σ i) + b)) :
    Δ (fun i => a * regular n (σ i) + b) < M n := by
  let i : Fin n := ⟨0, by omega⟩
  obtain ⟨j, hj⟩ := regular_diameter_even heven (σ i)
  have h := hf i (σ.symm j)
  simp only [Equiv.apply_symm_apply, add_sub_add_right_eq_sub, ← mul_sub, norm_mul, hj] at h
  apply Δ_lt_M_of_unit_disk (c := b) (by omega)
  intro k
  simp only [add_sub_cancel_right, norm_mul, norm_regular, mul_one]
  linarith

end Erdos1045
