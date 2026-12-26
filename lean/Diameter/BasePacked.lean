module

public import Diameter.DecodeAlphabet
public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Algebra.Algebra.Hom.Rat

/-!
# Complex separation for the rational positional encoding

The rational polynomial for reciprocal root differences also controls the
complex conjugates of every coordinate. The same base therefore separates
tuples after embedding a field of coordinates into the complex numbers.
-/

@[expose] public section

noncomputable section

namespace Erdos1045.Gap

open Polynomial
open scoped TensorProduct

theorem aeval_diff_complex {p : Polynomial ℚ} (h : p.Monic)
    {x y : ℂ} (hx : aeval x p = 0) (hy : aeval y p = 0) :
    aeval (x-y) (eliminant p h) = 0 := by
  let := h.finite_adjoinRoot
  let f := AdjoinRoot.liftAlgHom p (Algebra.ofId ℚ ℂ) x hx
  let g := AdjoinRoot.liftAlgHom p (Algebra.ofId ℚ ℂ) y hy
  let φ := Algebra.TensorProduct.lift f g (fun _ _ => Commute.all _ _)
  have hφ : φ (diff p) = x - y := by
    simp [φ, diff, f, g, Algebra.TensorProduct.lift_tmul]
    exact congrArg₂ (· - ·) (AdjoinRoot.liftAlgHom_root p (Algebra.ofId ℚ ℂ) x hx)
      (AdjoinRoot.liftAlgHom_root p (Algebra.ofId ℚ ℂ) y hy)
  have hh : aeval (diff p) (eliminant p h) = 0 :=
    Algebra.aeval_self_charpoly_lmul (R := ℚ) (diff p)
  rw [← hφ, aeval_algHom_apply, hh, map_zero]

theorem aeval_inv_sub_complex {p : Polynomial ℚ} (hp : p ≠ 0)
    {x y : ℂ} (hx : aeval x p = 0) (hy : aeval y p = 0) (hne : x ≠ y) :
    aeval (x-y)⁻¹ (polynomial p hp) = 0 := by
  let := invertibleOfNonzero (sub_ne_zero.mpr hne)
  rw [polynomial, aeval_def, ← invOf_eq_inv]
  apply (eval₂_reverse_eq_zero_iff _ _ _).mpr
  exact aeval_diff_complex (monic_mul_leadingCoeff_inv hp)
    (by rw [map_mul, hx, zero_mul]) (by rw [map_mul, hy, zero_mul])

theorem bound_complex {p : Polynomial ℚ} (hp : p ≠ 0)
    {x : ℂ} (hx : aeval x p = 0) : ‖x‖ < (height p : ℝ) := by
  have h : (p.map (algebraMap ℚ ℂ)).IsRoot x := by
    rwa [IsRoot.def, eval_map, ← aeval_def]
  have hb := h.norm_lt_cauchyBound (map_ne_zero hp)
  have hle : (p.map (algebraMap ℚ ℂ)).cauchyBound ≤
      (∑ i ∈ Finset.range p.natDegree, ‖(algebraMap ℚ ℂ) (p.coeff i)‖₊) /
      ‖(algebraMap ℚ ℂ) p.leadingCoeff‖₊ + 1 := by
    rw [cauchyBound, leadingCoeff_map, natDegree_map]
    gcongr
    refine Finset.sup_le fun i hi => ?_
    rw [coeff_map]
    exact Finset.single_le_sum (f := fun i => ‖(algebraMap ℚ ℂ) (p.coeff i)‖₊)
      (fun _ _ => bot_le) hi
  have hr := NNReal.coe_lt_coe.mpr (hb.trans_le hle)
  have hrat (q : ℚ) : ‖q‖ = |(q : ℝ)| := by rw [← Rat.norm_cast_real, Real.norm_eq_abs]
  simpa [height, hrat] using hr

theorem separated_complex {p : Polynomial ℚ} (hp : p ≠ 0)
    {x y : ℂ} (hx : aeval x p = 0) (hy : aeval y p = 0) (hne : x ≠ y) :
    (separation p hp : ℝ) < ‖x-y‖ := by
  have hh := bound_complex (nonzero hp) (aeval_inv_sub_complex hp hx hy hne)
  rw [norm_inv] at hh
  rw [separation, Rat.cast_inv]
  exact (inv_lt_comm₀ (by exact_mod_cast height_pos (polynomial p hp))
    (norm_pos_iff.mpr (sub_ne_zero.mpr hne))).mpr hh

end Erdos1045.Gap

namespace Erdos1045.Decode.Alphabet

open Finset Polynomial

variable {ι : Type} [Fintype ι] (A : Alphabet ι)

theorem norm_le_complex (i : ι) {x : ℂ} (hx : aeval x (A.pol i) = 0) : ‖x‖ ≤ (A.H : ℝ) := by
  refine (Gap.bound_complex (A.nz i) hx).le.trans ?_
  have hs := single_le_sum (f := fun i => Gap.height (A.pol i))
    (fun _ _ => (Gap.height_pos _).le) (mem_univ i)
  exact_mod_cast hs.trans (le_add_of_nonneg_left zero_le_one)

theorem gap_complex (i : ι) {x y : ℂ} (hx : aeval x (A.pol i) = 0)
    (hy : aeval y (A.pol i) = 0) (hne : x ≠ y) : (A.δ : ℝ) < ‖x-y‖ := by
  refine lt_of_le_of_lt ?_ (Gap.separated_complex (A.nz i)
    hx hy hne)
  have hs := single_le_sum
    (f := fun i => Gap.height (Gap.polynomial (A.pol i) (A.nz i)))
    (fun _ _ => (Gap.height_pos _).le) (mem_univ i)
  unfold δ Gap.separation J
  exact_mod_cast inv_anti₀ (Gap.height_pos _)
    (hs.trans (le_add_of_nonneg_left zero_le_one))

def packC : List ℂ → ℂ
  | [] => 0
  | x::xs => (A.B : ℂ) * packC xs + x

def ValidC : List ι → List ℂ → Prop
  | [], [] => True
  | i::is, x::xs => aeval x (A.pol i) = 0 ∧ ValidC is xs
  | _, _ => False

theorem split_complex {a b x y : ℂ} (h : (A.δ : ℝ) < ‖a-b‖)
    (hx : ‖x‖ ≤ (A.H : ℝ)) (hy : ‖y‖ ≤ (A.H : ℝ)) :
    (A.δ : ℝ) < ‖((A.B : ℂ)*a+x) - ((A.B : ℂ)*b+y)‖ := by
  have h₁ := mul_lt_mul_of_pos_left h A.B_pos
  rw [A.balance, ← abs_of_pos A.B_pos, ← Complex.norm_ratCast, ← norm_mul] at h₁
  have h₂ := norm_sub_le x y
  have h₃ := norm_sub_le ((A.B : ℂ)*a + x - ((A.B : ℂ)*b+y)) (x-y)
  rw [show ((A.B : ℂ)*a + x - ((A.B : ℂ)*b+y)) - (x-y) = A.B * (a-b) by ring] at h₃
  linarith

theorem packC_gap {is : List ι} {xs ys : List ℂ} (hx : A.ValidC is xs)
    (hy : A.ValidC is ys) (hne : xs ≠ ys) : (A.δ : ℝ) < ‖A.packC xs - A.packC ys‖ := by
  induction is generalizing xs ys with
  | nil => cases xs <;> cases ys <;> simp_all [ValidC]
  | cons i is ih =>
    cases xs with
    | nil => exact False.elim hx
    | cons x xs =>
      cases ys with
      | nil => exact False.elim hy
      | cons y ys =>
        rw [ValidC] at hx hy
        rw [packC, packC]
        by_cases e : xs = ys
        · subst ys
          rw [add_sub_add_left_eq_sub]
          exact A.gap_complex i hx.1 hy.1 (fun h => hne (by rw [h]))
        exact A.split_complex (ih hx.2 hy.2 e) (A.norm_le_complex i hx.1) (A.norm_le_complex i hy.1)

theorem packC_inj {is : List ι} {xs ys : List ℂ} (hx : A.ValidC is xs)
    (hy : A.ValidC is ys) (he : A.packC xs = A.packC ys) : xs = ys := by
  by_contra hne
  have h := A.packC_gap hx hy hne
  rw [he, sub_self, norm_zero] at h
  exact (lt_asymm A.δ_pos h)

omit [Fintype ι] in
theorem validC_of_valid {is : List ι} {xs : List ℝ} (h : A.Valid is xs) :
    A.ValidC is (xs.map ((↑) : ℝ → ℂ)) := by
  induction is generalizing xs with
  | nil => cases xs <;> simp_all [Valid, ValidC]
  | cons i is ih =>
    cases xs with
    | nil => exact False.elim h
    | cons x xs =>
      rw [Valid] at h
      rw [List.map_cons, ValidC]
      refine ⟨?_, ih h.2⟩
      let f : ℝ →ₐ[ℚ] ℂ := Complex.ofRealHom.toRatAlgHom
      change aeval (f x) (A.pol i) = 0
      rw [aeval_algHom_apply, (mem_rootsOf.mp h.1).2, map_zero]

theorem packC_ofReal (xs : List ℝ) :
    A.packC (xs.map ((↑) : ℝ → ℂ)) = A.pack xs := by
  induction xs with
  | nil => simp [packC, pack]
  | cons x xs ih => simp [packC, pack, ih]

end Erdos1045.Decode.Alphabet
