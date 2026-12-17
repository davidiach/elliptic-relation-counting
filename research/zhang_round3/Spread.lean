import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Local finite statements for spread-auxiliary.md and saddle-count.md.
There is no formalization of Ford's estimates or the analytic argument. -/
namespace Spread

theorem margins :
    (1/7:ℚ) < 0.143 ∧ (0.143:ℚ) < 0.1435 ∧
    (0.999^3*2.3^2:ℚ)/(133.66*0.51^2) > 0.151 ∧
    (0.999^3*2.2^2:ℚ)/(133.66*0.501^2) > 0.1438 ∧
    (1/6-0.0228:ℚ)/(128*0.501^2) > 0.00447 ∧
    (1000-1999*0.501:ℚ) < -1 ∧
    (0.146*2.3:ℚ)^2*(7/12)^3 < 0.029^2*3^3 ∧
    (0.029:ℚ) < 2*0.0042*(2/5)*3^2 ∧
    (0.143*2.2:ℚ)^2*(7/12)^3 < 0.043^2*(11/5)^3 ∧
    (0.043:ℚ) < 2*0.00446*(11/5)^2 := by norm_num

theorem groupedMass {ι : Type*} (s : Finset ι) (w : ι → ℚ) (M : ℚ)
    (hM : 0 ≤ M) (hw : ∀ i ∈ s, 0 ≤ w i ∧ w i ≤ M)
    (ht : ∑ i ∈ s, w i ≤ 1) : ∑ i ∈ s, w i ^ 2 ≤ M := by
  calc
    _ ≤ ∑ i ∈ s, M * w i := by
      apply Finset.sum_le_sum
      intro i hi
      rw [sq]
      exact mul_le_mul_of_nonneg_right (hw i hi).2 (hw i hi).1
    _ = M * ∑ i ∈ s, w i := (Finset.mul_sum _ _ _).symm
    _ ≤ M := by simpa using mul_le_mul_of_nonneg_left ht hM

/-- Some crossing bin has at least the average mass, for arbitrary finite weights. -/
theorem crossingBin {ι : Type*} (s : Finset ι) (w : ι → ℚ)
    (T : ℚ) (hT : 0 < T) (mass : T ≤ ∑ i ∈ s, w i) :
    ∃ i ∈ s, T ≤ (s.card : ℚ)*w i := by
  by_contra h
  have hn : s.Nonempty := by
    by_contra h0
    rw [Finset.not_nonempty_iff_eq_empty.mp h0, Finset.sum_empty] at mass
    exact (not_lt_of_ge mass) hT
  have bad : ∀ i ∈ s, (s.card : ℚ)*w i < T := by
    intro i hi
    exact lt_of_not_ge (fun hp => h ⟨i, hi, hp⟩)
  have sumlt := Finset.sum_lt_sum_of_nonempty hn bad
  rw [← Finset.mul_sum, Finset.sum_const, nsmul_eq_mul] at sumlt
  exact (not_lt_of_ge (mul_le_mul_of_nonneg_left mass (Nat.cast_nonneg s.card))) sumlt

theorem saddleMargins :
    (0.85:ℚ)^2 > 0.7 ∧ (0.85:ℚ)*(5/12) < 3/8 ∧
    (3/8:ℚ) < 5/12 ∧
    (3/8:ℚ)+3*(7/12)-2 = 1/8 ∧
    (1:ℚ)-3*(7/12)/2 = 1/8 ∧
    (3:ℚ)*(5/12) > 3/2-3*(5/12)/2 ∧
    (5/12:ℚ)+3*(7/12)-2 = 1/6 ∧
    (-5/12:ℚ)-2+3*(5/12) = -7/6 := by norm_num

/-- For the stated two moment powers, the integer-slot exponent is at least 3/8. -/
theorem slotLowerBound {t : ℚ} (h : 1-3*(7/12)/2 ≤ t+3*(7/12)-2) :
    3/8 ≤ t := by linarith

#print axioms margins
#print axioms groupedMass
#print axioms crossingBin
#print axioms saddleMargins
#print axioms slotLowerBound

/-- Exact rational comparisons in shorter-moments.md. -/
def taylor (x : ℚ) : ℚ := 1+x+x^2/2+x^3/6+x^4/24+x^5/120+x^6/720+x^7/5040+x^8/40320

theorem shorter :
    let d : ℚ := 2
    let e : ℚ := 7/4
    let b : ℚ := 193/100
    let I : ℚ := 1/6-1/64
    3/8 < (0.028:ℚ)*taylor (2*(31/20)-1/2) ∧
    3/8 < (0.046:ℚ)*taylor (2*(13/10)-1/2) ∧
    I = ((4/3-1)^2/2+(2-4/3)^2/4-(2-e)^2/4) ∧
    (I-(0.028*d^2+0.046*e^2)/4)/(2*(31/20)*(13/10)*d^2*e^2*0.501^2) >
      0.007087 ∧
    (0.143*2.2:ℚ)^2*(7/12)^3 < 0.0523^2*b^3 ∧
    0.0523 < 2*0.00708*b^2 ∧ 2*0.00708*b^2 = 0.052744584 ∧
    b^7*8^4 < 6.34^7 ∧ (5/12:ℚ)/8 = 5/96 := by norm_num [taylor]

#print axioms shorter
end Spread
