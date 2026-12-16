import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Ring

/-! Integer counting bound for varying scale intervals and unpruned paths.
The Fourier extension and the analytic estimates are outside this module. -/
namespace Tail

theorem single {k l x H : ℕ} (depth : k ≤ l) (base : 5^k ≤ H*3^k)
    (wide : x*3^l ≤ 5^l) :
    3^k * x^2 ≤ 3^l * H^2 := by
  obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le depth
  have cmp : x*3^m ≤ H*5^m := by
    apply Nat.le_of_mul_le_mul_left _ (show (0:ℕ) < 3^k from Nat.pow_pos (by decide))
    calc
      _ = x*3^(k+m) := by rw [pow_add]; ring
      _ ≤ 5^(k+m) := wide
      _ ≤ 3^k*(H*5^m) := by
        rw [pow_add]
        exact (Nat.mul_le_mul_right (5^m) base).trans_eq (by ring)
  have ss : x^2 ≤ 3^m * H^2 := by
    apply Nat.le_of_mul_le_mul_right _ (show (0:ℕ) < (3^m)^2 by
      exact Nat.pow_pos (Nat.pow_pos (by decide)))
    calc
      _ = (x*3^m)^2 := by ring
      _ ≤ (H*5^m)^2 := Nat.pow_le_pow_left cmp _
      _ = H^2*25^m := by rw [mul_pow, ← pow_mul, Nat.mul_comm m, pow_mul]; rfl
      _ ≤ H^2*(3*3^2)^m := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (by decide) _)
      _ = 3^m*H^2*(3^m)^2 := by rw [mul_pow, ← pow_mul, Nat.mul_comm 2 m, pow_mul]; ring
  exact (Nat.mul_le_mul_left (3^k) ss).trans_eq (by rw [pow_add]; ring)

theorem bound {d k H : ℕ} {a : Fin d → ℕ}
    (x : ∀ i, Fin (a i) → ℕ) (l : ((i : Fin d) → Fin (a i)) → ℕ)
    (base : 5^k ≤ H*3^k) (depth : ∀ j, k ≤ l j)
    (wide : ∀ j i, x i (j i)*3^(l j) ≤ 5^(l j)) :
    (3^k)^d * (∏ i, ∑ u, x i u ^ 2) ≤ (H^2)^d * ∑ j, (3^(l j))^d := by
  classical
  have a1 := Finset.prod_univ_sum (fun i => (Finset.univ : Finset (Fin (a i))))
      (fun i u => x i u ^ 2)
  simp only [Fintype.piFinset_univ] at a1
  rw [a1, Finset.mul_sum, Finset.mul_sum]
  apply Finset.sum_le_sum
  intro j _
  have hh : (∏ i, 3^k * x i (j i) ^ 2) ≤ ∏ _i : Fin d, 3^(l j) * H^2 :=
    Finset.prod_le_prod (fun i _ => single (depth j) base (wide j i))
  simpa [Finset.prod_mul_distrib, mul_comm, mul_pow] using hh

#print axioms bound
end Tail
