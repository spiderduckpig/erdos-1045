module

public import Diameter.AlgebraOpen

/-!
# Elimination with a family of unbounded auxiliary variables

The bounded variables are indexed by σ and the auxiliary variables by τ.
An arbitrary number of auxiliaries may diverge on different scales. A
single growing ball controls all of them at once.
-/

@[expose] public section

noncomputable section

namespace Erdos1045.Elimination.Multi

open Filter Topology MvPolynomial

variable {σ τ : Type*} [Fintype σ] [Fintype τ]

def project (x : (σ ⊕ τ) → ℝ) : σ → ℝ := x ∘ Sum.inl

omit [Fintype σ] [Fintype τ] in
lemma continuous_project : Continuous (project (σ := σ) (τ := τ)) :=
  continuous_pi fun i => continuous_apply (Sum.inl i)

def multiBall (K : Set (σ → ℝ)) (k : ℕ) : Set ((σ ⊕ τ) → ℝ) :=
  (project ⁻¹' K) ∩ Metric.closedBall 0 ((k : ℝ) + 1)

lemma eventually_multiBall {K : Set (σ → ℝ)} {x : (σ ⊕ τ) → ℝ}
    (hx : project x ∈ K) : ∀ᶠ k in atTop, x ∈ multiBall K k := by
  filter_upwards [tendsto_natCast_atTop_atTop.eventually (eventually_ge_atTop ‖x‖)] with k hk
  refine ⟨hx, ?_⟩
  rw [Metric.mem_closedBall, dist_zero_right]
  exact hk.trans (le_add_of_nonneg_right zero_le_one)

variable [DecidableEq σ] [DecidableEq τ]

/-- All auxiliary variables are absent from each readout. -/
def multiPoly (g : MvPolynomial ((σ ⊕ τ)) ℚ) (v : σ) (D : ℕ)
    (p : MvPolynomial σ ℚ) : Polynomial ℚ :=
  fixedPoly g (Sum.inl v) D (rename Sum.inl p)

theorem multiPoly_ne_zero (g : MvPolynomial ((σ ⊕ τ)) ℚ) (v : σ) (D : ℕ)
    (p : MvPolynomial σ ℚ) : multiPoly g v D p ≠ 0 :=
  fixedPoly_ne_zero _ _ _ _

theorem multiPoly_degree (g : MvPolynomial ((σ ⊕ τ)) ℚ) (v : σ) (D : ℕ)
    (p : MvPolynomial σ ℚ) :
    (multiPoly g v D p).natDegree ≤ D ^ (Fintype.card σ + Fintype.card τ) := by
  rw [← Fintype.card_sum]
  exact fixedPoly_degree _ _ _ _

/-- A single polynomial recovers all observables on the chosen projection,
even if an auxiliary coordinate of the minimizing sequence is unbounded. -/
theorem multi_recovery (g : MvPolynomial ((σ ⊕ τ)) ℚ) (v : σ) (D : ℕ)
    (he : Even (D + 1)) (hd : 1 ≤ D) (hdeg : g.totalDegree ≤ D + 1)
    (hn : ∀ x : (σ ⊕ τ) → ℝ, 0 ≤ aeval x g)
    (K : Set (σ → ℝ)) (hK : IsCompact K) (hK0 : (0 : σ → ℝ) ∈ K)
    (hint : ∀ x : (σ ⊕ τ) → ℝ, project x ∈ K → aeval x g < 1 → K ∈ 𝓝 (project x))
    (L : (σ → ℝ) → ℝ) (hL : Continuous L) (hLn : ∀ y, 0 ≤ L y)
    (hLg : ∀ x : (σ ⊕ τ) → ℝ, project x ∈ K → L (project x) ≤ aeval x g)
    (B : ℝ) (hB : ∀ y ∈ K, L y = 0 → y v ≤ B)
    (happ : ∀ b < B, ∃ x : (σ ⊕ τ) → ℝ, project x ∈ K ∧ aeval x g = 0 ∧ b < x (Sum.inl v)) :
    ∃ y ∈ K, L y = 0 ∧ y v = B ∧ ∀ p : MvPolynomial σ ℚ,
      Polynomial.aeval (aeval y p) (multiPoly g v D p) = 0 := by
  let r := fun n : ℕ => 1 / ((n : ℝ) + 1)
  have hr : Tendsto r atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  have hc (n : ℕ) : IsCompact (multiBall (τ := τ) K n) :=
    (isCompact_closedBall _ _).inter_left (hK.isClosed.preimage continuous_project)
  have hne (n : ℕ) : (multiBall (τ := τ) K n).Nonempty := by
    refine ⟨0, hK0, ?_⟩
    rw [Metric.mem_closedBall, dist_self]
    positivity
  choose f hf hmin using fun n : ℕ =>
    (hc n).exists_isMinOn (hne n) (continuous_perturb g (Sum.inl v) D (r n)).continuousOn
  obtain ⟨y, hy, φ, hφ, hfy⟩ := hK.tendsto_subseq
    (x := fun n => project (f n)) (fun n => (hf n).1)
  let t := r ∘ φ
  let Xs := f ∘ φ
  have hproj : Tendsto (fun n => project (Xs n)) atTop (𝓝 y) := hfy
  have hv : Tendsto (fun n => Xs n (Sum.inl v)) atTop (𝓝 (y v)) :=
    (continuous_apply v).continuousAt.tendsto.comp hproj
  have ht : Tendsto t atTop (𝓝 0) := hr.comp hφ.tendsto_atTop
  have ht0 : ∀ n, 0 < t n := by intro n; dsimp [t, r]; positivity
  have ht1 : ∀ n, t n ≤ 1 := by
    intro n
    dsimp [t, r]
    exact (div_le_one (by positivity)).mpr (le_add_of_nonneg_left (by positivity))
  have hcmp (u : (σ ⊕ τ) → ℝ) (hu : project u ∈ K) :
      ∀ᶠ n in atTop, perturb g (Sum.inl v) D (t n) (Xs n) ≤ perturb g (Sum.inl v) D (t n) u := by
    filter_upwards [hφ.tendsto_atTop.eventually (eventually_multiBall hu)] with n hn'
    exact hmin (φ n) hn'
  obtain ⟨u, hu, hu0, _⟩ := happ (B - 1) (sub_lt_self B one_pos)
  let cost := fun n => t n ^ 2 * powers D (Xs n) + (1 - t n) * aeval (Xs n) g
  have hc0 : Tendsto cost atTop (𝓝 0) :=
    vanishing_cost he hn ht ht1 hv hu0 (hcmp u hu)
  have hy0 : L y = 0 := by
    have hlim := ((tendsto_const_nhds (x := (1 : ℝ))).sub ht).mul
      (hL.continuousAt.tendsto.comp hproj)
    have hle : ∀ n, (1 - t n) * L (project (Xs n)) ≤ cost n := by
      intro n
      exact (mul_le_mul_of_nonneg_left (hLg _ (hf (φ n)).1)
        (sub_nonneg.mpr (ht1 n))).trans
          (le_add_of_nonneg_left (mul_nonneg (sq_nonneg _) (powers_nonneg he _)))
    exact le_antisymm (by simpa using le_of_tendsto_of_tendsto' hlim hc0 hle) (hLn y)
  have hyv : y v = B := by
    refine le_antisymm (hB y hy hy0) (le_of_not_gt ?_)
    intro hlt
    obtain ⟨u', hu', hu0', hv'⟩ := happ (y v) hlt
    exact hv'.not_ge (limit_ge_competitor he hn ht ht0 ht1 hv hu0' (hcmp u' hu'))
  have hs : ∀ᶠ n in atTop, Stationary (gradient g) (Sum.inl v) D (t n) (Xs n) := by
    filter_upwards [hc0.eventually (eventually_lt_nhds (by norm_num : (0 : ℝ) < 1/2)),
      ht.eventually (eventually_lt_nhds (by norm_num : (0 : ℝ) < 1/2)),
      hc0.eventually (eventually_lt_nhds (by positivity : (0 : ℝ) < 1 / ((D : ℝ) + 1)))]
      with n hcost htiny hpow
    have hp0 := mul_nonneg (sq_nonneg (t n)) (powers_nonneg he (Xs n))
    have hg1 : aeval (Xs n) g < 1 := by
      by_contra! hge
      have := mul_le_mul_of_nonneg_left hge (sub_nonneg.mpr (ht1 n))
      unfold cost at hcost
      linarith only [this, hp0, hcost, htiny]
    have hp1 := small_power_interior he hd (ht0 n) (ht1 n)
      (lt_of_le_of_lt (le_add_of_nonneg_right
        (mul_nonneg (sub_nonneg.mpr (ht1 n)) (hn (Xs n)))) hpow)
    have hrad : 1 / t n = (φ n : ℝ) + 1 := by simp [t, r]
    rw [hrad] at hp1
    have hb : Metric.closedBall (0 : (σ ⊕ τ) → ℝ) ((φ n : ℝ) + 1) ∈ 𝓝 (Xs n) :=
      Metric.closedBall_mem_nhds_of_mem (by rwa [Metric.mem_ball, dist_zero_right])
    have hk : project ⁻¹' K ∈ 𝓝 (Xs n) :=
      continuous_project.continuousAt.preimage_mem_nhds (hint _ (hf (φ n)).1 hg1)
    exact stationary_of_isLocalMin ((hmin (φ n)).isLocalMin (inter_mem hk hb))
  refine ⟨y, hy, hy0, hyv, fun p => ?_⟩
  let z := fun n => t n + (1 - t n) * aeval (project (Xs n)) p
  have hz : Tendsto z atTop (𝓝 (aeval y p)) := by
    have hp := (continuous_value p).continuousAt.tendsto.comp hproj
    simpa [z] using ht.add (((tendsto_const_nhds (x := (1 : ℝ))).sub ht).mul hp)
  apply trailing_zero ht hz ht0
  filter_upwards [hs] with n hsn
  have hdet := canonDet_zero (gradient_le_of_degree_le g D hdeg) hsn (rename Sum.inl p)
  rw [aeval_rename] at hdet
  exact hdet

end Erdos1045.Elimination.Multi
