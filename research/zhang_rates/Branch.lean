import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Finite algebra behind the ordinate-branch obstruction.  The spanning step for
net determinants and the valuation bound on the weights are proved in branch.md.
-/

namespace Branch

variable {R : Type*} [CommRing R] {s : ℕ}

abbrev Pattern (s : ℕ) := Fin s → Bool

/-- Each column has a two-point cardinal interpolation basis. -/
def selector (u : Fin s → Bool → R) (inv : Fin s → Bool → R)
    (b : Pattern s) (x : Fin s → R) : R :=
  ∏ i, (x i - u i (!(b i))) * inv i (b i)

theorem is_delta (u inv : Fin s → Bool → R)
    (sep : ∀ i j, (u i j - u i (!j)) * inv i j = 1)
    (b a : Pattern s) :
    selector u inv b (fun i => u i (a i)) = if a = b then 1 else 0 := by
  classical
  by_cases h : a = b
  · subst a
    simp [selector, sep]
  · rw [ite_eq_right h]
    obtain ⟨i, hi⟩ : ∃ i, a i ≠ b i := Function.ne_iff.mp h
    have swapped : a i = !(b i) := by
      cases ha : a i <;> cases hb : b i <;> simp_all
    unfold selector
    exact Finset.prod_eq_zero (Finset.mem_univ i) (by simp [swapped])

/-- Any rule that recovers all selector values must have exactly the
tensor Lagrange coefficients, even over a ring with zero divisors. -/
theorem forced (u inv : Fin s → Bool → R) (x : Fin s → R)
    (sep : ∀ i j, (u i j - u i (!j)) * inv i j = 1)
    (w : Pattern s → R)
    (recovery : ∀ b, selector u inv b x =
      ∑ a : Pattern s, w a * selector u inv b (fun i => u i (a i))) (b : Pattern s) :
    w b = selector u inv b x := by
  rw [recovery]
  simp [is_delta u inv sep]

/-- Every surviving pattern in a freely varying subcube needs its own probe. -/
theorem probes {m : ℕ} (u inv : Fin s → Bool → R) (x : Fin s → R)
    (sep : ∀ i j, (u i j - u i (!j)) * inv i j = 1)
    (w : Pattern s → R)
    (recovery : ∀ b, selector u inv b x =
      ∑ a : Pattern s, w a * selector u inv b (fun i => u i (a i)))
    (f : Pattern m → Pattern s) (inj : Function.Injective f)
    (survive : ∀ a, selector u inv (f a) x ≠ 0)
    (tested : Finset (Pattern s)) (off : ∀ b, b ∉ tested → w b = 0) :
    2^m ≤ tested.card := by
  classical
  have sub : Finset.univ.image f ⊆ tested := by
    intro b hb
    obtain ⟨a, _, rfl⟩ := Finset.mem_image.mp hb
    by_contra miss
    exact survive a ((forced u inv x sep w recovery (f a)).symm.trans (off _ miss))
  have h := Finset.card_le_card sub
  rw [Finset.card_image_of_injective _ inj, Finset.card_univ] at h
  simpa [Pattern, Fintype.card_fun] using h

/-- Residual for an affine abscissa in the five-parameter family. -/
def residual (a b c d e ξ y β t : R) :=
  let X := ξ + t * β
  y^2 + ((1+(a-1)*t)*X+c*t)*y -
    (X^3 + b*t*X^2+d*t*X+t+(e-1)*t^2)

theorem expand (a b c d e ξ y β t : R) :
    residual a b c d e ξ y β t =
      (y^2+ξ*y-ξ^3) +
      ((β+(a-1)*ξ+c)*y-3*ξ^2*β-b*ξ^2-d*ξ-1)*t +
      ((a-1)*β*y-3*ξ*β^2-2*b*ξ*β-d*β+1-e)*t^2 -
      β^2*(β+b)*t^3 := by
  unfold residual
  ring

theorem exceptional [IsDomain R] (b β : R) (h : β^2*(β+b) = 0) :
    β = 0 ∨ β = -b := by
  rcases mul_eq_zero.mp h with h | h
  · exact Or.inl (eq_zero_of_pow_eq_zero h)
  · exact Or.inr (eq_neg_of_add_eq_zero_left h)

/-- Finite tradeoff.  If c lists of at most 2^(u*s) points cover 2^n
candidates, a branch budget 2^v forces this input-size ceiling.
Here the list count c is bounded by 2^a, and at most e columns are exceptional. -/
theorem ceiling {n a u s e v : ℕ}
    (cover : (2:ℕ)^n ≤ 2^a * (2^u)^s)
    (budget : (2:ℕ)^(s-e) ≤ 2^v) :
    n ≤ a + u * (v+e) := by
  rw [← pow_mul, ← pow_add] at cover
  have h := (Nat.pow_le_pow_iff_right (by decide : 1 < 2)).mp cover
  have h' := (Nat.pow_le_pow_iff_right (by decide : 1 < 2)).mp budget
  exact h.trans (Nat.add_le_add_left (Nat.mul_le_mul_left u (by omega : s ≤ v+e)) a)

#print axioms probes
#print axioms expand
#print axioms exceptional
#print axioms ceiling

end Branch
