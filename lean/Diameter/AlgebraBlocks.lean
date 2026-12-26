module

public import Diameter.AlgebraAux
public import Diameter.AlgebraSize

/-!
# Balanced blocks of unordered pair products

Number the edges in increasing order of the second endpoint, then take
the residue of the edge number modulo the number of blocks. Both the
constraint product and the objective product use this same partition.
-/

@[expose] public section

noncomputable section

namespace Erdos1045.Blocks

open MvPolynomial Finset Penalty

variable {n b : ℕ}

/-- There are b+1 blocks. -/
abbrev Label (b : ℕ) := Fin (b+1)

/-- Ceiling of the number of pairs divided by the number of blocks. -/
def width (n b : ℕ) := (n.choose 2 + b) / (b+1)

def number (e : Edge n) : ℕ := e.2.val.choose 2 + e.1.val

def label (b : ℕ) (e : Edge n) : Label b :=
  ⟨number e % (b+1), Nat.mod_lt _ (Nat.succ_pos _)⟩

def fiber (n : ℕ) (j : Label b) := (pairs n).filter fun e => label b e = j

lemma number_lt {e : Edge n} (he : e ∈ pairs n) {j : ℕ} (hj : e.2.val < j) :
    number e < j.choose 2 := by
  have hi : e.1.val < e.2.val := mem_pairs.mp he
  apply lt_of_lt_of_le _ (Nat.choose_le_choose 2 hj)
  unfold number
  rw [Nat.choose_succ_succ' _ 1, Nat.choose_one_right, show 1 + 1 = 2 by rfl]
  omega

lemma number_inj {e f : Edge n} (he : e ∈ pairs n) (hf : f ∈ pairs n)
    (h : number e = number f) : e = f := by
  rcases lt_trichotomy e.2.val f.2.val with hlt | heq | hgt
  · have h' := number_lt he hlt
    unfold number at h h'
    omega
  · unfold number at h
    rw [heq] at h
    exact Prod.ext (Fin.ext (Nat.add_left_cancel h)) (Fin.ext heq)
  · have h' := number_lt hf hgt
    unfold number at h h'
    omega

theorem fiber_card (n : ℕ) (j : Label b) : (fiber n j).card ≤ width n b := by
  have hwidth : n.choose 2 ≤ width n b * (b+1) := by
    unfold width
    have hm := Nat.mod_lt (n.choose 2 + b) (by omega : 0 < b+1)
    have hd := Nat.div_add_mod (n.choose 2 + b) (b+1)
    rw [Nat.mul_comm]
    omega
  let f : fiber n j → Fin (width n b) := fun e =>
    ⟨number e.val / (b+1), (Nat.div_lt_iff_lt_mul (Nat.succ_pos b)).mpr
      ((number_lt (mem_filter.mp e.property).1 e.val.2.isLt).trans_le hwidth)⟩
  have hinj : Function.Injective f := by
    intro e d he
    obtain ⟨he₁, he₂⟩ := mem_filter.mp e.property
    obtain ⟨hd₁, hd₂⟩ := mem_filter.mp d.property
    apply Subtype.ext
    apply number_inj he₁ hd₁
    have hq : number e.val / (b+1) = number d.val / (b+1) := congrArg Fin.val he
    have hr : number e.val % (b+1) = number d.val % (b+1) :=
      congrArg Fin.val (he₂.trans hd₂.symm)
    have ha := Nat.mod_add_div (number e.val) (b+1)
    rw [hr, hq, Nat.mod_add_div] at ha
    exact ha.symm
  simpa only [Fintype.card_coe, Fintype.card_fin] using Fintype.card_le_of_injective f hinj

def part (n : ℕ) (j : Label b) : Poly n := ∏ e ∈ fiber n j, squared e

def wall (n : ℕ) (j : Label b) : Poly n := ∏ e ∈ fiber n j, residual e

theorem product_parts (n b : ℕ) : (∏ j : Label b, part n j) = product n :=
  Finset.prod_fiberwise (pairs n) (label b) squared

theorem product_walls (n b : ℕ) : (∏ j : Label b, wall n j) = Barrier.boundary n :=
  Finset.prod_fiberwise (pairs n) (label b) residual

theorem degree_fiber (p : Edge n → Poly n) (h : ∀ e, (p e).totalDegree ≤ 2)
    (j : Label b) : (∏ e ∈ fiber n j, p e).totalDegree ≤ 2 * width n b := by
  refine (totalDegree_finsetProd _ _).trans ?_
  calc
    _ ≤ ∑ _e ∈ fiber n j, 2 := sum_le_sum fun e _ => h e
    _ ≤ 2 * width n b := by
      rw [sum_const, smul_eq_mul, mul_comm]
      exact Nat.mul_le_mul_left 2 (fiber_card n j)

theorem part_degree (n : ℕ) (j : Label b) : (part n j).totalDegree ≤ 2 * width n b :=
  degree_fiber squared squared_degree j

theorem wall_degree (n : ℕ) (j : Label b) : (wall n j).totalDegree ≤ 2 * width n b :=
  degree_fiber residual (fun e => (totalDegree_sub_C_le _ _).trans (squared_degree e)) j

end Erdos1045.Blocks
