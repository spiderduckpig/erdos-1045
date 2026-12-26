module

public import Diameter.Decode
public import Diameter.AlgebraInterpolation

/-!
# Finite recovery with grouped polynomial products

The decoder applies to every linear readout by the same determinant rule.
Both the number of rows and the degree of the output have growth at most
n^((2+o(1))n). This is a size bound, not a bit-cost bound.
-/

@[expose] public section
noncomputable section

namespace Erdos1045.Decode.GroupedReader

open Finset Penalty

def reader (n : ℕ) : Reader (Index n) := ⟨Grouped.readout, Grouped.readout_ne_zero⟩

abbrev degreeBound := Grouped.degreeBound

theorem reader_bound (n : ℕ) : (reader n).Bounded (degreeBound n) :=
  ⟨Grouped.degreeBound_pos n, Grouped.readout_degree⟩

def proposals (n : ℕ) : Finset (Index n → ℝ) := by
  classical
  exact ((reader n).partials (positions n)).image (unpack (positions n))

def accepted (n : ℕ) : Finset (Index n → ℝ) :=
  (proposals n).filter fun x => loss x = 0

theorem accepted_card (n : ℕ) : (accepted n).card ≤ degreeBound n := by
  classical
  exact (card_filter_le _ _).trans
    (card_image_le.trans ((reader n).card_partials (reader_bound n) _))

theorem mem_accepted {n : ℕ} {x : Index n → ℝ} (h : (reader n).Readable x)
    (hx : loss x = 0) : x ∈ accepted n := by
  classical
  refine mem_filter.mpr ⟨?_,hx⟩
  refine mem_image.mpr ⟨_,(reader n).mem_partials h (positions n),?_⟩
  funext i
  exact unpack_map x (all_positions n i)

theorem accepted_max (n : ℕ) : ∃ x ∈ accepted n, x none = M n := by
  obtain ⟨x,hx,hm,hr⟩ := Grouped.exists_recovery n
  exact ⟨x,mem_accepted hr hx,hm⟩

theorem accepted_nonempty (n : ℕ) : (accepted n).Nonempty := by
  obtain ⟨x,hx,_⟩ := accepted_max n
  exact ⟨x,hx⟩

def answer (n : ℕ) : ℝ :=
  if h : (accepted n).Nonempty then (accepted n).sup' h (fun x => x none) else 0

theorem value (n : ℕ) : M n = answer n := by
  obtain ⟨x,hx,he⟩ := accepted_max n
  rw [answer, dite_eq_left (accepted_nonempty n)]
  apply le_antisymm
  · exact he.ge.trans (le_sup' (fun y => y none) hx)
  · exact sup'_le _ _ fun y hy => value_le_M (mem_filter.mp hy).2

def winners (n : ℕ) : Finset (Index n → ℝ) :=
  (accepted n).filter fun x => x none = answer n

theorem winners_nonempty (n : ℕ) : (winners n).Nonempty := by
  obtain ⟨x,hx,he⟩ := accepted_max n
  exact ⟨x,mem_filter.mpr ⟨hx,he.trans (value n)⟩⟩

theorem winner_optimal {n : ℕ} {x : Index n → ℝ} (h : x ∈ winners n) :
    Optimal (points x) := by
  obtain ⟨ha,hm⟩ := mem_filter.mp h
  exact optimal_of_recovery (mem_filter.mp ha).2 (hm.trans (value n).symm)

end Erdos1045.Decode.GroupedReader
