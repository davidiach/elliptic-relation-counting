import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination

/-! Pairing signed Laurent indices in the polynomial-space calculation.
This checks the exact change of coordinates and cost identities. The analytic
complexity estimates and the construction for longer blocks are separate. -/

namespace PairDigits

def pack (R x y : ℤ) : ℤ × ℤ × ℤ :=
  let a := -((y-R*x)/(R^2))
  (a, x-R*a, (y-R*x) % (R^2))

theorem pack_iff {R x y a b c : ℤ} (p : 0 < R) :
    pack R x y = (a,b,c) ↔
      x = R*a+b ∧ y = R*b+c ∧ 0 ≤ c ∧ c < R^2 := by
  have p2 : 0 < R^2 := by positivity
  have div : -((y-R*x)/(R^2)) = a ∧ (y-R*x)%(R^2) = c ↔
      y-R*x = R^2*(-a)+c ∧ 0 ≤ c ∧ c < R^2 := by
    rw [neg_eq_iff_eq_neg, Int.ediv_emod_unique p2, add_comm c, eq_comm (a := R^2 * -a + c)]
  simp only [pack, Prod.mk.injEq]
  constructor
  · rintro ⟨ha,hb,hc⟩
    rw [ha] at hb
    obtain ⟨he,hc1,hc2⟩ := div.mp ⟨ha,hc⟩
    exact ⟨by linarith, by rw [← hb]; linarith, hc1, hc2⟩
  · rintro ⟨hx,hy,hc1,hc2⟩
    obtain ⟨ha,hc⟩ := div.mpr ⟨by rw [hx,hy]; ring, hc1, hc2⟩
    exact ⟨ha, by rw [ha]; linarith, hc⟩

theorem size {R x y a b c : ℤ} (p : 0 < R)
    (hx : |x| ≤ R^3) (hy : |y| ≤ R^3) (h : pack R x y = (a,b,c)) :
    |a| ≤ 3*R^2 ∧ |b| ≤ 2*R^2 ∧ |c| ≤ R^2 := by
  obtain ⟨rfl,rfl,lo,hi⟩ := (pack_iff p).mp h
  obtain ⟨xl,xh⟩ := abs_le.mp hx
  obtain ⟨yl,yh⟩ := abs_le.mp hy
  have cube : R^2 ≤ R^3 := by
    have := mul_le_mul_of_nonneg_left (show 1 ≤ R by omega) (sq_nonneg R)
    linarith
  have hb : |b| ≤ 2*R^2 := by
    apply abs_le.mpr
    constructor <;> apply (mul_le_mul_iff_right₀ p).mp <;> linarith
  obtain ⟨bl,bh⟩ := abs_le.mp hb
  refine ⟨abs_le.mpr ⟨?_,?_⟩,hb,by rw [abs_of_nonneg lo]; exact hi.le⟩ <;>
    apply (mul_le_mul_iff_right₀ p).mp <;> linarith

theorem sums {A : Type*} [AddCommMonoid A] {R : ℤ} (p : 0 < R)
    (S : Finset (ℤ × ℤ)) (U : Finset (ℤ × ℤ × ℤ)) (f : ℤ × ℤ → A)
    (support : ∀ a b c : ℤ, (a,b,c) ∈ U ↔
      (R*a+b,R*b+c) ∈ S ∧ 0 ≤ c ∧ c < R^2) :
    (∑ z ∈ S, f z) = ∑ t ∈ U, f (R*t.1+t.2.1,R*t.2.1+t.2.2) := by
  let dec := fun t : ℤ × ℤ × ℤ => (R*t.1+t.2.1,R*t.2.1+t.2.2)
  have inv : ∀ z : ℤ × ℤ, dec (pack R z.1 z.2) = z := by
    rintro ⟨x,y⟩
    generalize h : pack R x y = t
    obtain ⟨a,b,c⟩ := t
    obtain ⟨hx,hy,_⟩ := (pack_iff p).mp h
    exact Prod.ext hx.symm hy.symm
  refine Finset.sum_bij (fun z _ => pack R z.1 z.2) ?_ ?_ ?_ ?_
  · rintro ⟨x,y⟩ hz
    change pack R x y ∈ U
    generalize h : pack R x y = t
    obtain ⟨a,b,c⟩ := t
    obtain ⟨rfl,rfl,hc⟩ := (pack_iff p).mp h
    exact (support a b c).mpr ⟨hz,hc⟩
  · intro x _ y _ h
    exact (inv x).symm.trans ((congrArg dec h).trans (inv y))
  · rintro ⟨a,b,c⟩ hu
    obtain ⟨hz,hc⟩ := (support a b c).mp hu
    exact ⟨_,hz,(pack_iff p).mpr ⟨rfl,rfl,hc⟩⟩
  · intro z _
    exact congrArg f (inv z).symm

theorem budget (u : ℝ) :
    let k := 2+2*u
    let j := 1+2*(1+2*u)/3
    (k+j)+2*j+(k+2) = 11+8*u := by
  dsimp
  ring

theorem clock {c u : ℝ} (hc : 0 < c) (hu : 0 < u)
    (hc2 : c^2 = 22) (hu2 : 8*u^2 = 55) :
    (11+8*u)/c+(1+5/u)*c/2 = c+√80 ∧
    (14+14*u)/c < c+√80 ∧ c+√80 < 3*√21 := by
  have s := Real.sqrt_pos_of_pos (show (0:ℝ) < 80 by norm_num)
  have s2 := Real.sq_sqrt (show (0:ℝ) ≤ 80 by norm_num)
  have t := Real.sqrt_pos_of_pos (show (0:ℝ) < 21 by norm_num)
  have t2 := Real.sq_sqrt (show (0:ℝ) ≤ 21 by norm_num)
  have cs : c*√80 = 16*u := by
    have h : (c*√80)^2 = (16*u)^2 := by rw [mul_pow]; nlinarith
    nlinarith [mul_pos hc s]
  refine ⟨?_,?_,?_⟩
  · field_simp
    linear_combination -u*hc2 + 5*hc2 - 2*hu2 - 2*u*cs
  · apply (div_lt_iff₀ hc).mpr
    linarith
  · have ub : u < 27/10 := by nlinarith
    nlinarith

#print axioms pack_iff
#print axioms size
#print axioms sums
#print axioms clock
end PairDigits
