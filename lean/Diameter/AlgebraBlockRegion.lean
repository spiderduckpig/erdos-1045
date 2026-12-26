module

public import Diameter.AlgebraBlockEnergy

/-!
# Compactness of the bounded block coordinates

A small penalty bounds each product coordinate independently of any
reciprocal. All strict competitors can be placed in this region. The
bound on a diameter boundary is independent of the size of the region.
-/

@[expose] public section

noncomputable section

namespace Erdos1045.Blocks

open MvPolynomial Penalty Finset Filter Topology
open Elimination.Multi (project)

variable {n b : ℕ}

def bound (n b : ℕ) : ℝ := 4 ^ width n b + 1

def radius (n b : ℕ) : ℝ := bound n b ^ (b+1) + bound n b + 4

lemma radius_pos (n b : ℕ) : 0 < radius n b := by unfold radius bound; positivity

def region (n b : ℕ) : Set (Inner n b → ℝ) :=
  Metric.closedBall 0 (radius n b) ∩ {y | Feasible (points (data y))}

lemma data_continuous : Continuous (data (n := n) (b := b)) :=
  continuous_pi fun _ => continuous_apply _

lemma region_compact (n b : ℕ) : IsCompact (region n b) := by
  apply (isCompact_closedBall _ _).inter_right
  simp only [feasible_iff, Set.ofPred_forall]
  exact isClosed_iInter fun _ => isClosed_iInter fun _ =>
    isClosed_eq (((Elimination.continuous_value _).comp data_continuous).max
      continuous_const) continuous_const

lemma region_zero (n b : ℕ) : (0 : Inner n b → ℝ) ∈ region n b := by
  constructor
  · rw [Metric.mem_closedBall, dist_self]
    exact (radius_pos n b).le
  · exact feasible_zero n

lemma part_bound {y : Index n → ℝ} (hf : Feasible (points y)) (j : Label b) :
    |aeval y (part n j)| ≤ 4 ^ width n b := by
  rw [part, map_prod, Finset.abs_prod]
  calc
    _ ≤ ∏ _e ∈ fiber n j, (4 : ℝ) := by
      refine Finset.prod_le_prod₀ (fun _ _ => abs_nonneg _) ?_
      intro e _
      rw [squared_eval, abs_of_nonneg (sq_nonneg _)]
      nlinarith [hf e.1 e.2, norm_nonneg (points y e.1 - points y e.2)]
    _ ≤ _ := by
      rw [prod_const]
      exact pow_le_pow_right₀ (by norm_num) (fiber_card n j)

private lemma bound_of_sq {x y r : ℝ} (h : (x - y) ^ 2 < 1) (hy : |y| ≤ r) :
    |x| < r + 1 := by
  have hs : |x-y| < 1 := by
    rwa [← sq_lt_sq₀ (abs_nonneg _) zero_le_one, sq_abs, one_pow]
  have hh := abs_add_le (x-y) y
  rw [sub_add_cancel] at hh
  linarith

lemma small_interior {y : Inner n b → ℝ} (hf : Feasible (points (data y)))
    (h : aeval y (storePart n b) < 1) :
    Metric.closedBall 0 (radius n b) ∈ 𝓝 y := by
  rw [storePart_eval] at h
  have hp : 0 ≤ ∑ i ∈ anchors n, ‖points (data y) i‖ ^ 2 :=
    sum_nonneg fun _ _ => sq_nonneg _
  have hs : 0 ≤ ∑ j : Label b,
      (y (Sum.inr j) - aeval (data y) (part n j)) ^ 2 :=
    sum_nonneg fun _ _ => sq_nonneg _
  have hv := sq_nonneg (y (value n b) - ∏ j : Label b, y (Sum.inr j))
  have hj (j : Label b) : |y (Sum.inr j)| < bound n b := by
    have hle := single_le_sum
      (f := fun k => (y (Sum.inr k) - aeval (data y) (part n k)) ^ 2)
      (fun _ _ => sq_nonneg _) (mem_univ j)
    exact bound_of_sq (by linarith) (part_bound hf j)
  have hi (i : Fin n) : ‖points (data y) i‖ < 3 := by
    let a : Fin n := ⟨0, Nat.zero_lt_of_lt i.isLt⟩
    have ha : a ∈ anchors n := mem_filter.mpr ⟨mem_univ _, rfl⟩
    have hle := single_le_sum (f := fun j => ‖points (data y) j‖ ^ 2)
      (fun _ _ => sq_nonneg _) ha
    have hb : ‖points (data y) a‖ < 1 := by nlinarith
    have he := norm_sub_le (points (data y) i - points (data y) a) (-points (data y) a)
    rw [sub_neg_eq_add, sub_add_cancel, norm_neg] at he
    linarith [hf i a]
  have hb : 0 < bound n b := by unfold bound; positivity
  have hpow := pow_pos hb (b+1)
  have hr : 3 < radius n b := by unfold radius; linarith
  apply Metric.closedBall_mem_nhds_of_mem
  rw [Metric.mem_ball, dist_zero_right, pi_norm_lt_iff (radius_pos n b)]
  intro i
  rw [Real.norm_eq_abs]
  rcases i with (_ | ⟨i, c⟩) | j
  · have hprod : |∏ j : Label b, y (Sum.inr j)| ≤ bound n b ^ (b+1) := by
      rw [Finset.abs_prod]
      have hm := Finset.prod_le_prod₀ (s := univ) (f := fun j : Label b => |y (Sum.inr j)|)
        (g := fun _ => bound n b) (fun _ _ => abs_nonneg _) (fun j _ => (hj j).le)
      simpa [Label] using hm
    change |y (value n b)| < _
    exact (bound_of_sq (by linarith) hprod).trans (by unfold radius; linarith)
  · cases c
    · exact ((Complex.abs_re_le_norm (points (data y) i)).trans_lt (hi i)).trans hr
    · exact ((Complex.abs_im_le_norm (points (data y) i)).trans_lt (hi i)).trans hr
  · exact (hj j).trans (by unfold radius; linarith)

lemma region_interior (x : Full n b → ℝ) (hx : project x ∈ region n b)
    (h : aeval x (energy n b) < 1) : region n b ∈ 𝓝 (project x) := by
  have hf : Feasible (points (data (project x))) := hx.2
  refine inter_mem (small_interior hf ((storePart_le_energy x).trans_lt h)) ?_
  have hn := residual_nonzero x h
  rw [Barrier.boundary, map_prod, prod_ne_zero_iff] at hn
  have hs : ∀ᶠ y in 𝓝 (project x), ∀ e ∈ pairs n, aeval (data y) (residual e) < 0 := by
    refine (eventually_all_finset _).mpr fun e he => ?_
    have hle := max_eq_right_iff.mp ((feasible_iff _).mp hf e he)
    have ht := hle.lt_of_ne (hn e he)
    exact ((Elimination.continuous_value _).comp data_continuous).continuousAt.eventually
      (eventually_lt_nhds ht)
  filter_upwards [hs] with y hy
  exact (feasible_iff _).mpr fun e he => max_eq_right (hy e he).le

end Erdos1045.Blocks
