import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Nat.Log
import Mathlib.Data.Nat.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Exact group-count inequalities and grid inequalities for window.md.
No formal claim about numerical quadrature or elliptic curves. -/
namespace Window

def axes (t x : ℕ) := 1 + 2 * Nat.clog t x

theorem single {t x : ℕ} (ht : 1 < t) (hx : 1 < x) (h : t ≤ x ^ 2) :
    Nat.log 2 t * axes t x ≤ 4 * axes 2 x ∧
    axes 2 x ≤ Nat.clog 2 t * axes t x := by
  have two : 1 < (2:ℕ) := by decide
  have base : 2 ^ Nat.log 2 t ≤ t :=
    (Nat.le_log_iff_pow_le two (by omega : t ≠ 0)).mp (le_refl _)
  have ex := Nat.le_pow_clog two x
  have a : Nat.log 2 t ≤ Nat.clog 2 x * 2 := by
    apply (Nat.pow_le_pow_iff_right two).mp
    rw [pow_mul]
    exact (base.trans h).trans (Nat.pow_le_pow_left ex 2)
  have b : Nat.log 2 t * (Nat.clog t x - 1) ≤ Nat.clog 2 x := by
    apply (Nat.pow_le_pow_iff_right two).mp
    rw [pow_mul]
    exact (Nat.pow_le_pow_left base _).trans ((Nat.pow_pred_clog_lt_self ht hx).le.trans ex)
  have c : Nat.clog 2 x ≤ Nat.clog 2 t * Nat.clog t x := by
    apply Nat.clog_le_of_le_pow
    rw [pow_mul]
    exact (Nat.le_pow_clog ht x).trans (Nat.pow_le_pow_left (Nat.le_pow_clog two t) _)
  have a' : (Nat.clog t x - 1).succ = Nat.clog t x := by
    have := Nat.clog_pos ht hx
    omega
  have b' : Nat.log 2 t * Nat.clog t x ≤ Nat.clog 2 x + Nat.log 2 t := by
    simpa only [← Nat.mul_succ, a'] using Nat.add_le_add_right b (Nat.log 2 t)
  have := Nat.clog_pos two ht
  unfold axes
  constructor <;> nlinarith

theorem groups {t d : ℕ} (ht : 1 < t) (x : Fin d → ℕ)
    (hx : ∀ i, 1 < x i) (h : ∀ i, t ≤ x i ^ 2) :
    (Nat.log 2 t)^d * (∏ i, axes t (x i)) ≤ 4^d * (∏ i, axes 2 (x i)) ∧
    (∏ i, axes 2 (x i)) ≤ (Nat.clog 2 t)^d * (∏ i, axes t (x i)) := by
  constructor
  · have hh : (∏ i, Nat.log 2 t * axes t (x i)) ≤ ∏ i, 4 * axes 2 (x i) :=
      Finset.prod_le_prod (fun i _ => (single ht (hx i) (h i)).1)
    simpa [Finset.prod_mul_distrib] using hh
  · have hh : (∏ i, axes 2 (x i)) ≤ ∏ i, Nat.clog 2 t * axes t (x i) :=
      Finset.prod_le_prod (fun i _ => (single ht (hx i) (h i)).2)
    simpa [Finset.prod_mul_distrib] using hh

theorem grid {r : ℕ} (hr : 1 ≤ r) :
    16*r^3 ≤ (8*r*Nat.sqrt r)^2 ∧
    r*(8*r*Nat.sqrt r)^2 ≤ (8*r^2)^2 := by
  have hb : 1 ≤ Nat.sqrt r := Nat.le_sqrt.mpr hr
  have ha : r ≤ 4 * (Nat.sqrt r)^2 := by nlinarith [Nat.sqrt_le_add r]
  constructor
  · nlinarith [Nat.mul_le_mul_left (r^2) ha]
  · nlinarith [Nat.mul_le_mul_left (r^3) (Nat.sqrt_le' r)]

#print axioms groups
#print axioms grid

end Window
