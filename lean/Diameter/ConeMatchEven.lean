module

public import Diameter.ConeUnique
public import Diameter.ConeMatchLarge
public import Diameter.WordLocalized

@[expose] public section

namespace Erdos1045.Cone

variable {m : ℕ} [NeZero m] {x : Fin (2*m) → ℂ}

/-- The single forbidden offset, uniformly over the finite and infinite ranges. -/
theorem noLong_even (hm : 8 ≤ m) : Word.NoLong m := by
  by_cases hu : m ≤ 63
  · exact (Plain.localizes_all hm hu).noLong hm hu
  exact fun _ hz ho _ => no_long_large (by omega) ho hz

/-- Every ordered optimizer has a unique antiperiodic word of diameter contacts. -/
theorem contacts_even (hn : 16 ≤ 2*m) (ho : BoundaryOrder x) (hz : Optimal x) :
    ∃! s, Word.Anti s ∧ Word.Contacts s x :=
  contacts_of_no_long (by omega) (noLong_even (by omega)) ho hz

theorem no_long_even (hn : 16 ≤ 2*m) (ho : BoundaryOrder x) (hz : Optimal x) :
    ∀ i j, (j-i).val = m+2 → ‖x i - x j‖ < 2 :=
  (hz.word_iff_no_long (by omega) ho).mp (contacts_even hn ho hz)

/-- In boundary order the opposite pairs are all diameters. -/
theorem matching_even (hn : 16 ≤ 2*m) (ho : BoundaryOrder x) (hz : Optimal x) :
    ∀ i, ‖x i - x (i + Word.half m)‖ = 2 := by
  obtain ⟨_,⟨_,hc⟩,_⟩ := contacts_even hn ho hz
  exact hc.opposite

/-- Under an arbitrary labeling there is exactly one injective assignment of
diameter partners, and it is involutive. -/
theorem assignment_even (hn : 16 ≤ 2*m) (hz : Optimal x) :
    ∃ u, Perfect x u ∧ ∀ v, Function.Injective v → (∀ i, ‖x i - x (v i)‖ = 2) → v = u :=
  assignment_of_no_long (by omega) (noLong_even (by omega)) hz

theorem perfect_even (hn : 16 ≤ 2*m) (hz : Optimal x) : ∃! u, Perfect x u := by
  obtain ⟨u,hu,ht⟩ := assignment_even hn hz
  exact ⟨u,hu,fun v hv => ht v hv.1.injective hv.2⟩

end Erdos1045.Cone

namespace Erdos1045

/-- For even orders at least sixteen every maximizer has a unique perfect
matching by diameter pairs. -/
theorem Optimal.perfect_matching {n : ℕ} {z : Fin n → ℂ} (hz : Optimal z)
    (hn : 16 ≤ n) (he : Even n) :
    ∃! u : Fin n → Fin n, Function.Involutive u ∧ ∀ i, ‖z i - z (u i)‖ = 2 := by
  obtain ⟨m,hm⟩ := he
  rw [← two_mul] at hm
  subst n
  have : NeZero m := ⟨by omega⟩
  exact Cone.perfect_even hn hz

end Erdos1045
