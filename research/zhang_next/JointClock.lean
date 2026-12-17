import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination

/-! Integer identities and cost arithmetic for the joint exponent split.
The analytic estimates and the interpretation of the resulting leading
coefficient as a running-time bound are outside this module. -/
namespace JointClock

def energy2 (l n k : ℤ) := l*(l-1) + n*(n+1) + 2*n*k
def q2 (b n w : ℤ) := 2*w - 2*b^2*n - b
def cone (q k : ℤ) : ℤ := (if q < 0 then 1 else 0) - (if k < 0 then 1 else 0)

/-- Euclidean division works for either sign of the original index. -/
theorem split_iff {R b l k h r : ℤ} (p : 0 < R) :
    (b*l+k)/R = h ∧ (b*l+k)%R = r ↔ k = R*h+r-b*l ∧ 0 ≤ r ∧ r < R := by
  rw [Int.ediv_emod_unique p]
  omega

theorem split_exists {R : ℤ} (p : 0 < R) (b l k : ℤ) :
    ∃ h r : ℤ, k = R*h+r-b*l ∧ 0 ≤ r ∧ r < R :=
  ⟨_, _, (split_iff p).mp ⟨rfl, rfl⟩⟩

/-- Only the combined index multiplies x. The degree and the signed
cone still use the full geometric index. -/
theorem change {b l n k R h r : ℤ} (d : k = R*h+r-b*l) (x : ℤ) :
    (b*l+k)*x = R*(h*x)+r*x ∧
    energy2 l n k = l*(l-1)+n*(n+1)+2*n*(R*h+r-b*l) ∧
    cone (q2 b n (b*l+k)) k = cone (q2 b n (R*h+r)) (R*h+r-b*l) ∧
    2*k+1 = 2*(R*h+r-b*l)+1 := by
  subst k
  rw [show b*l+(R*h+r-b*l) = R*h+r by ring]
  exact ⟨by ring, rfl, rfl, rfl⟩

/-- The completed-square identity is valid off the cone as well. -/
theorem energy (b l n k : ℤ) :
    4*b^2*energy2 l n k =
      (2*(b*l+k)-b)^2 + 4*k^2 + 4*b^2*n*(n+1) - b^2 -
      4*q2 b n (b*l+k)*k := by
  unfold energy2 q2
  ring

theorem digits {R H h r x B : ℤ} (p : 0 < R) (lo : 0 ≤ r) (hi : r < R)
    (wide : |R*h+r| ≤ R*H) (small : |x| ≤ B) :
    |h| ≤ H ∧ |h*x| ≤ H*B ∧ |r*x| ≤ R*B := by
  obtain ⟨a,b⟩ := abs_le.mp wide
  have hh : |h| ≤ H := by
    refine abs_le.mpr ⟨?_, ?_⟩
    · by_contra! hneg
      have z := mul_le_mul_of_nonneg_left (show h ≤ -H-1 by omega) p.le
      linarith
    · exact (mul_le_mul_iff_right₀ p).mp (by linarith)
  rw [abs_mul, abs_mul, abs_of_nonneg lo]
  exact ⟨hh, mul_le_mul hh small (abs_nonneg _) ((abs_nonneg _).trans hh),
    mul_le_mul hi.le small (abs_nonneg _) p.le⟩

/-- The exponent of (K J) J² (K B²) with K on the 2+2u scale
and one radix split on the 1+2u scale. -/
noncomputable def analytic (u : ℝ) : ℝ :=
  (2+2*u + (1+(1+2*u)/2)) + 2*(1+(1+2*u)/2) + (2+2*u+2)

theorem accounting (u : ℝ) : analytic u = 21/2 + 7*u := by
  unfold analytic
  ring

theorem dimension (a t d : ℕ) :
    (a + 2*t + 4*d) + (t + 2*d) = a + 3*t + 6*d := by omega

theorem clock :
    2+2*(3:ℝ) = 8 ∧ 1+(1+2*(3:ℝ))/2 = 9/2 ∧ analytic 3 = 63/2 ∧
    7*(2+2*(3:ℝ)) = 56 ∧
    analytic 3 / √21 + (1+6/3)*√21/2 = 3*√21 ∧ 56 / √21 < 3*√21 := by
  have p := Real.sqrt_pos_of_pos (show (0:ℝ) < 21 by norm_num)
  have sq := Real.sq_sqrt (show (0:ℝ) ≤ 21 by norm_num)
  rw [accounting]
  refine ⟨by norm_num, by norm_num, by norm_num, by norm_num, ?_, ?_⟩
  · rw [← eq_sub_iff_add_eq, div_eq_iff p.ne']
    linarith
  · apply (div_lt_iff₀ p).mpr
    linarith


/-- Optimality only for this two-parameter cost expression. -/
theorem envelope {u c : ℝ} (hu : 0 < u) (hc : 0 < c) :
    3*√21 ≤ analytic u / c + (1+6/u)*c/2 := by
  have sq := Real.sq_sqrt (show (0:ℝ) ≤ 21 by norm_num)
  apply (mul_le_mul_iff_right₀ (show 0 < 2*c*u from
    mul_pos (mul_pos (by norm_num) hc) hu)).mp
  rw [← sub_nonneg]
  have z : 2*c*u*(analytic u / c + (1+6/u)*c/2) - 2*c*u*(3*√21) =
      u*(c-√21)^2 + (2*√21*u-6*c)^2/6 := by
    rw [accounting]
    field_simp
    linear_combination -(6*u+4*u^2) * sq
  rw [z]
  exact add_nonneg (mul_nonneg hu.le (sq_nonneg _)) (div_nonneg (sq_nonneg _) (by norm_num))

theorem gain : 3*√(21:ℝ) < √24 + √80 := by
  have c := Real.sq_sqrt (show (0:ℝ) ≤ 21 by norm_num)
  have a := Real.sq_sqrt (show (0:ℝ) ≤ 24 by norm_num)
  have b := Real.sq_sqrt (show (0:ℝ) ≤ 80 by norm_num)
  have s : (√24 * √80)^2 = (1920:ℝ) := by rw [mul_pow, a, b]; norm_num
  have z : (0:ℝ) ≤ √24 * √80 := mul_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
  have l : (85:ℝ) < 2*(√24 * √80) := by nlinarith
  by_contra! hn
  have p := mul_self_le_mul_self
    (add_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)) hn
  linarith

#print axioms split_iff
#print axioms split_exists
#print axioms change
#print axioms energy
#print axioms digits
#print axioms accounting
#print axioms dimension
#print axioms clock
#print axioms envelope
#print axioms gain
end JointClock

namespace JointClock

/-- Reindex an arbitrary finite support simultaneously on all axes. The
    integrand can couple the coordinates, so no product hypothesis is needed.
    The second set may be specified directly by range and energy tests. -/
theorem sum_all_axes {ι M : Type*} [AddCommMonoid M]
    {R : ℤ} (p : 0 < R) (shift : ι → ℤ)
    (S : Finset (ι → ℤ)) (U : Finset ((ι → ℤ) × (ι → ℤ)))
    (support : ∀ h r, (h,r) ∈ U ↔
      (∀ i, 0 ≤ r i ∧ r i < R) ∧ (fun i => R*h i + r i - shift i) ∈ S)
    (f : (ι → ℤ) → M) :
    (∑ k ∈ S, f k) =
      ∑ u ∈ U, f (fun i => R*u.1 i + u.2 i - shift i) := by
  let enc := fun (k : ι → ℤ) =>
    ((fun i => (shift i + k i) / R), (fun i => (shift i + k i) % R))
  let dec := fun (u : (ι → ℤ) × (ι → ℤ)) (i : ι) => R*u.1 i + u.2 i - shift i
  have inv : ∀ k, dec (enc k) = k := by
    intro k
    funext i
    dsimp [dec, enc]
    have h := Int.emod_add_mul_ediv (shift i + k i) R
    linarith
  refine Finset.sum_bij (fun k _ => enc k) ?_ ?_ ?_ ?_
  · intro k hk
    apply (support _ _).mpr
    constructor
    · intro i
      exact ⟨Int.emod_nonneg _ (by omega), Int.emod_lt_of_pos _ p⟩
    · change dec (enc k) ∈ S
      rwa [inv]
  · intro a _ b _ hab
    exact (inv a).symm.trans ((congrArg dec hab).trans (inv b))
  · rintro ⟨h,r⟩ hu
    obtain ⟨bounds,mem⟩ := (support h r).mp hu
    refine ⟨dec (h,r),mem,?_⟩
    have hh : ∀ i, (shift i + dec (h,r) i)/R = h i ∧
        (shift i + dec (h,r) i)%R = r i := by
      intro i
      apply (Int.ediv_emod_unique p).mpr
      exact ⟨by dsimp [dec]; ring, bounds i⟩
    exact Prod.ext (funext fun i => (hh i).1) (funext fun i => (hh i).2)
  · intro k _
    exact congrArg f (inv k).symm

#print axioms sum_all_axes
end JointClock
