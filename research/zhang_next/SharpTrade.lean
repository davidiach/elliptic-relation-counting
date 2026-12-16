import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Exact exponent arithmetic for the two-level parameter family.
The hypotheses encode strict separation *in powers*. Equal powers can
require an additional logarithmic comparison. No analytic estimates,
complexity bounds or claims about all algorithms are formalized here. -/
namespace SharpTrade

variable {F : Type*} [Field F] [LinearOrder F] [IsStrictOrderedRing F]

/-- The ceiling forces the exponent of the outer moment to be nonnegative. -/
def moment (w : F) : F := max 0 (1 - 3*w/2)
def suppression (w : F) : F := 2*w - 1
def primeLoss (w : F) : F := 1 - w
def innerException (w : F) : F := w/7
def trial (w : F) : F := 3*w/7
def block (w : F) : F := w/2
def inner (w : F) : F := 4*w/7

def totalTime (w : F) : F := max (inner w) (max (trial w) (block w))
def totalLoss (w : F) : F := max (primeLoss w) (innerException w)

def admissible (w : F) : Prop :=
  moment w < suppression w ∧ innerException w ≤ primeLoss w

theorem range_iff {w : F} :
    admissible w ↔ 4/7 < w ∧ w ≤ 7/8 := by
  unfold admissible moment suppression innerException primeLoss
  rw [max_lt_iff]
  constructor
  · rintro ⟨⟨_, a⟩, b⟩
    exact ⟨by linarith, by linarith⟩
  · rintro ⟨a, b⟩
    exact ⟨⟨by linarith, by linarith⟩, by linarith⟩

theorem costs {w : F} (h : admissible w) :
    0 < trial w ∧ trial w < block w ∧ block w < inner w ∧
    totalTime w = 4*w/7 ∧ totalLoss w = 1-w ∧
    16/49 < totalTime w ∧ totalTime w ≤ 1/2 := by
  obtain ⟨a,b⟩ := range_iff.mp h
  have t : trial w < block w := by unfold trial block; linarith
  have u : block w < inner w := by unfold block inner; linarith
  have c : totalTime w = 4*w/7 := by
    unfold totalTime
    rw [max_eq_right t.le, max_eq_left u.le]
    rfl
  have d : totalLoss w = 1-w := max_eq_left h.2
  exact ⟨by unfold trial; linarith, t, u, c, d, by linarith, by linarith⟩

/-- Among schedules passing these power conditions and with time power
at most a, the smallest loss power is attained by w = 7a/4. -/
theorem frontier {a : F} (lo : 16/49 < a) (hi : a ≤ 1/2) :
    admissible (7*a/4) ∧ totalTime (7*a/4) = a ∧ totalLoss (7*a/4) = 1-7*a/4 ∧
    ∀ w : F, admissible w → totalTime w ≤ a → 1-7*a/4 ≤ totalLoss w := by
  have h : admissible (7*a/4) := range_iff.mpr ⟨by linarith, by linarith⟩
  obtain ⟨_,_,_,c,d,_,_⟩ := costs h
  refine ⟨h, by rw [c]; ring, d, ?_⟩
  intro w hw ht
  obtain ⟨_,_,_,cw,dw,_,_⟩ := costs hw
  linarith

theorem third (w : F) (hw : w = 7/12) :
    admissible w ∧ moment w = 1/8 ∧ suppression w = 1/6 ∧
    suppression w - moment w = 1/24 ∧ innerException w = 1/12 ∧
    primeLoss w = 5/12 ∧ trial w = 1/4 ∧ block w = 7/24 ∧
    inner w = 1/3 ∧ totalTime w = 1/3 ∧ totalLoss w = 5/12 := by
  subst w
  norm_num [admissible, moment, suppression, innerException, primeLoss, trial,
    block, inner, totalTime, totalLoss, max_def]

theorem third_optimal {w : F} (h : admissible w) (ht : totalTime w ≤ 1/3) :
    5/12 ≤ totalLoss w := by
  have e := (frontier (F := F) (a := 1/3) (by norm_num) (by norm_num)).2.2.2 w h ht
  linarith

#print axioms range_iff
#print axioms costs
#print axioms frontier
#print axioms third
#print axioms third_optimal
end SharpTrade
