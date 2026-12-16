import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Exact savings for the integer mesh λ = 3n and rational safety margins.
No Fourier estimates or asymptotic bounds are assumed formalized. -/
namespace Endpoint

def height (alpha i : ℚ) : ℚ := min (i/4) (min (i-alpha) (alpha-i/2))

theorem meshLeft {n x : ℚ} (h : x ≤ n) :
    height (3*n) (3*n+x) = x := by
  unfold height
  rw [min_eq_left (show 3*n+x-3*n ≤ 3*n-(3*n+x)/2 by linarith)]
  rw [min_eq_right (by linarith)]
  ring

theorem meshRight {n x : ℚ} (h : 0 ≤ x) :
    height (3*n) (4*n+x) = n-x/2 := by
  unfold height
  rw [min_eq_right (show 3*n-(4*n+x)/2 ≤ 4*n+x-3*n by linarith)]
  rw [min_eq_right (by linarith)]
  ring

theorem triangle (n : ℕ) :
    (∑ i ∈ Finset.range n, ((i:ℚ)+1)) = (n:ℚ)*(n+1)/2 := by
  induction n with
  | zero => simp
  | succ n ih => rw [Finset.sum_range_succ, ih, Nat.cast_succ]; ring

theorem mesh (n : ℕ) :
    (∑ i ∈ Finset.range n, height (3*n) (3*n+((i:ℚ)+1))) +
    (∑ i ∈ Finset.range (2*n), height (3*n) (4*n+((i:ℚ)+1))) =
    (3*(n:ℚ))^2/6 := by
  have left : (∑ i ∈ Finset.range n, height (3*n) (3*n+((i:ℚ)+1))) =
      ∑ i ∈ Finset.range n, ((i:ℚ)+1) := by
    apply Finset.sum_congr rfl
    intro i hi
    apply meshLeft
    exact_mod_cast (show i + 1 ≤ n from Finset.mem_range.mp hi)
  have right : (∑ i ∈ Finset.range (2*n), height (3*n) (4*n+((i:ℚ)+1))) =
      ∑ i ∈ Finset.range (2*n), ((n:ℚ)-((i:ℚ)+1) * (2:ℚ)⁻¹) := by
    apply Finset.sum_congr rfl
    intro i _
    rw [← div_eq_mul_inv]
    apply meshRight
    have hp : (0:ℚ) ≤ (i:ℚ) := Nat.cast_nonneg i
    linarith
  rw [left, right, Finset.sum_sub_distrib, Finset.sum_const, Finset.card_range,
    nsmul_eq_mul, ← Finset.sum_mul, triangle, triangle]
  push_cast
  ring

theorem margins :
    (1/6-24/1000 : ℚ)/(128*(51/100)^2) > 428/100000 ∧
    ((99/100)^3*36 : ℚ)/((13366/100)*(51/100)^2) > 9/10 ∧
    (84/10000*(1/4) : ℚ)^2*9^7 > (438/100)^2 ∧
    (84/10000*(2/5) : ℚ)^2*8^7 > (438/100)^2 := by
  norm_num

#print axioms mesh
#print axioms margins
end Endpoint

theorem commonCutoff :
    (4.38:ℚ)^2*(7/12)^3 < 0.12^2*(13/2)^3 ∧
    (0.14:ℚ) < 0.0084*(2/5)*(13/2)^2 := by norm_num

#print axioms commonCutoff
