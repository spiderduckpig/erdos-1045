module

public import Diameter.Defs
public import Diameter.EvenTrial
public import Diameter.IntervalTrials

/-!
# A uniform trial bound for all even orders from sixteen
-/

@[expose] public section

namespace Erdos1045.EvenTrial

variable {n : ℕ}

theorem uniform_lt (he : Even n) (hn : 16 ≤ n) : 0.236 < Real.log (M n / (n : ℝ) ^ n) := by
  by_cases hl : 128 ≤ n
  · exact lt_trans (by norm_num) (log_lt he hl)
  · exact GridTrial.uniform_lt he hn (by obtain ⟨k, hk⟩ := he; omega)

theorem uniform_lower (he : Even n) (hn : 16 ≤ n) :
    0.224 ≤ Real.log (M n / (n : ℝ) ^ n) :=
  le_trans (by norm_num) (uniform_lt he hn).le

end Erdos1045.EvenTrial
