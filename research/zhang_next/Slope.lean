import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The integer box and energy bounds in slope_obstruction.md.
The analytic lower bound and asymptotic specialization are outside this file. -/
namespace Slope

theorem box {a L m B X D K u v j : ℤ}
    (hL : 1 ≤ L) (ha : 8 * L ≤ a) (hj : 2*j+1 = a)
    (hD : L < D) (hm : 3*a-1 ≤ m) (hB : 3 ≤ B)
    (hX : 0 < X)
    (hlo : m * (X^2 * D) ≤ a * (3*K)) (hhi : a * (3*K) < (m+1)*(X^2*D))
    (hu : -L ≤ u ∧ u < L) (hv : -L ≤ v ∧ v < L) :
    0 < j ∧ 0 < m-v ∧
    a * (3*K) < B^2 * (m-v) * (X^2*D) ∧
    (1 ≤ 1+u ∧ 1+u < D ∧ (m-v)*(X^2*D) ≤ a * (3*K) ↔ 0 ≤ u ∧ 0 ≤ v) := by
  have p : 0 < X^2 * D := mul_pos (pow_pos hX 2) (by omega)
  have pv : 0 < m-v := by omega
  have b : 9 ≤ B^2 := by nlinarith
  have slope : m+1 ≤ B^2 * (m-v) := by
    have := mul_le_mul_of_nonneg_right b pv.le
    linarith
  refine ⟨by omega,pv,hhi.trans_le (mul_le_mul_of_nonneg_right slope p.le),?_⟩
  constructor
  · rintro ⟨h,_,z⟩
    have := (mul_lt_mul_iff_left₀ p).mp (z.trans_lt hhi)
    omega
  · rintro ⟨h,r⟩
    exact ⟨by omega,by omega,(mul_le_mul_of_nonneg_right (by omega) p.le).trans hlo⟩

theorem energy {a L m X D K u v j d : ℤ}
    (hL : 1 ≤ L) (ha : 8 * L ≤ a) (hj : 2*j+1 = a)
    (hD : L < D) (hm : 3*a-1 ≤ m)
    (hK : 0 < K) (hX : 0 < X) (hd : 1 ≤ d) (hb : 8*d*a ≤ X)
    (hlo : m * (X^2 * D) ≤ a * (3*K))
    (hu : -L ≤ u ∧ u < L) (hv : -L ≤ v ∧ v < L) :
    0 < (1+u+D*j)*(m-v) ∧
    64*d^2*((1+u+D*j)*(m-v)) ≤ 6*K := by
  have jp : 1 ≤ j := by omega
  have dp : 0 < D := by omega
  have ap : 0 < a := by omega
  have pv : 0 < m-v := by omega
  have upper : 1+u+D*j ≤ D*a := by nlinarith
  have pos : 0 < 1+u+D*j := by nlinarith
  have z := mul_le_mul upper (show m-v ≤ 2*m by omega) pv.le (mul_pos dp ap).le
  have sq : 64 * d^2 * a^2 ≤ X^2 := by
    have : 0 ≤ 8*d*a := mul_nonneg (by omega) ap.le
    nlinarith
  refine ⟨mul_pos pos pv, ?_⟩
  apply (mul_le_mul_iff_left₀ (pow_pos hX 2)).mp
  calc
    _ ≤ 64*d^2*(D*a*(2*m))*X^2 := mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left z (mul_nonneg (by decide) (sq_nonneg d))) (sq_nonneg X)
    _ = (128*d^2*a)*(m*(X^2*D)) := by ring
    _ ≤ (128*d^2*a)*(a*(3*K)) := mul_le_mul_of_nonneg_left hlo
        (mul_nonneg (mul_nonneg (by decide) (sq_nonneg d)) ap.le)
    _ = 6*K*(64*d^2*a^2) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left sq (by omega)

#print axioms box
#print axioms energy
end Slope
