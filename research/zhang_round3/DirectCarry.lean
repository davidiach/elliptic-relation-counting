import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Local integer certificates for direct-carry.md.
The Fourier and cyclotomic argument is outside this module. -/
namespace DirectCarry

theorem norm_identity (A u r : ℤ) :
    (u+A*r)^2 + (A*u-r)^2 = (A^2+1)*(u^2+r^2) := by ring

/-- At the last feasible output, either way to increment it leaves the
ball. The smaller of the two increments gives the residual bound. -/
theorem gap {A u r R : ℤ} (ha : 2 ≤ A)
    (ok : u^2+r^2 ≤ R)
    (stop : ∀ a b : ℤ, a+A*b = u+A*r+1 → R < a^2+b^2) :
    (u+A*r)^2 ≤ (A^2+1)*R ∧
    (A^2+1)*(R-(u^2+r^2)) < 2*(u+A*r)+A*(A^2+1)+1 := by
  have pos : 0 < A^2+1 := by nlinarith
  constructor
  · have h := mul_le_mul_of_nonneg_left ok pos.le
    linarith [norm_identity A u r, sq_nonneg (A*u-r)]
  · by_cases s : 2*(A*u-r) ≤ A^2+1-A
    · have h := mul_lt_mul_of_pos_left (stop (u+1) r (by ring)) pos
      have g := mul_le_mul_of_nonneg_left s (show 0 ≤ A by linarith)
      linarith
    · have h := mul_lt_mul_of_pos_left (stop (u+1-A) (r+1) (by ring)) pos
      have g := mul_le_mul_of_nonneg_left (le_of_not_ge s)
        (show 0 ≤ A^2+1-A by nlinarith)
      linarith [mul_pos (show 0 < A by omega) pos]

theorem small_output {A u r t : ℤ} (ha : 2 ≤ A) (s : u+A*r = t)
    (small : 4*t^2 < A^2) : t^2 ≤ u^2+r^2 := by
  have b : -A < 2*t ∧ 2*t < A := by
    constructor
    · by_contra! h
      nlinarith [mul_self_le_mul_self (show 0 ≤ A by omega) (show A ≤ -(2*t) by omega)]
    · by_contra! h
      nlinarith [mul_self_le_mul_self (show 0 ≤ A by omega) h]
  have z : u = t-A*r := by linarith
  rw [z]
  rcases lt_trichotomy r 0 with n|q|p
  · have m : A*r ≤ -A := by nlinarith
    nlinarith [mul_nonneg_of_nonpos_of_nonpos (show A*r ≤ 0 by omega)
      (show A*r-2*t ≤ 0 by omega), sq_nonneg r]
  · subst r
    simp
  · have m : A ≤ A*r := by nlinarith
    nlinarith [mul_nonneg (show 0 ≤ A*r by omega)
      (show 0 ≤ A*r-2*t by omega), sq_nonneg r]

#print axioms norm_identity
#print axioms gap
#print axioms small_output
end DirectCarry
