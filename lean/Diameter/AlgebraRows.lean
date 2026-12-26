module

public import Diameter.AlgebraGrowth
public import Mathlib.Data.Nat.Choose.Bounds

/-!
# The number of rows for a linear readout

Split each exponent into its residue modulo D and its quotient. If
the total degree is at most sD, the quotient vector has degree at most
s. The row count is therefore at most D^s times choose(2s,s).
-/

@[expose] public section

noncomputable section

namespace Erdos1045.Elimination

open MvPolynomial

variable {σ : Type*} [Fintype σ] [DecidableEq σ]

theorem simplex_card_sharp {D N : ℕ} (hd : 0 < D) (hN : N ≤ Fintype.card σ * D) :
    Fintype.card (simplex σ N) ≤
      (Fintype.card σ + Fintype.card σ).choose (Fintype.card σ) * D ^ Fintype.card σ := by
  let q : simplex σ N → (σ →₀ ℕ) := fun m =>
    Finsupp.equivFunOnFinite.symm (fun i => m.val i / D)
  have hq (m : simplex σ N) : q m ∈ simplex σ (Fintype.card σ) := by
    rw [mem_simplex, Finsupp.degree_eq_sum]
    apply le_of_mul_le_mul_right _ hd
    rw [Finset.sum_mul]
    have hm := mem_simplex.mp m.property
    rw [Finsupp.degree_eq_sum] at hm
    exact (Finset.sum_le_sum (fun i _ => Nat.div_mul_le_self (m.val i) D)).trans
      (hm.trans hN)
  let f : simplex σ N → simplex σ (Fintype.card σ) × (σ → Fin D) := fun m =>
    (⟨q m, hq m⟩, fun i => ⟨m.val i % D, Nat.mod_lt _ hd⟩)
  have hf : Function.Injective f := by
    intro a b he
    apply Subtype.ext
    ext i
    have hm : a.val i % D = b.val i % D := congrArg Fin.val
      (congrFun (congrArg Prod.snd he) i)
    have hdiv : a.val i / D = b.val i / D :=
      congrArg (fun e : simplex σ (Fintype.card σ) => e.val i) (congrArg Prod.fst he)
    have ha := Nat.mod_add_div (a.val i) D
    rw [hm, hdiv, Nat.mod_add_div] at ha
    exact ha.symm
  simpa only [Fintype.card_prod, simplex_card, Fintype.card_fun, Fintype.card_fin]
    using Fintype.card_le_of_injective f hf

theorem rows_linear_le (D : ℕ) (hd : 0 < D) (v : σ) (p : MvPolynomial σ ℚ)
    (hp : p.totalDegree ≤ 1) :
    Fintype.card (simplex σ (truncation D p)) ≤ 4 ^ Fintype.card σ * D ^ Fintype.card σ := by
  have hs : 1 ≤ Fintype.card σ := Fintype.card_pos_iff.mpr ⟨v⟩
  have hn : truncation D p ≤ Fintype.card σ * D := by
    unfold truncation
    calc
      _ ≤ Fintype.card σ * (D-1) + Fintype.card σ := Nat.add_le_add_left (hp.trans hs) _
      _ = _ := by rw [← Nat.mul_succ, show (D-1).succ = D by omega]
  refine (simplex_card_sharp hd hn).trans (Nat.mul_le_mul_right _ ?_)
  have h := Nat.choose_le_two_pow (Fintype.card σ + Fintype.card σ) (Fintype.card σ)
  exact h.trans_eq (by rw [← two_mul, pow_mul]; rfl)

end Erdos1045.Elimination
