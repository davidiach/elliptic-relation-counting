import Mathlib.Algebra.Polynomial.Roots
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

/-!
The exceptional columns of the affine deformation, over fields of arbitrary
characteristic. The set T is indexed by distinct nodal abscissas x, all nonzero.
The equations h₀ through h₃ are precisely vanishing of the four coefficients
from Branch.expand, with α = a₁ - 1 and β x the individual abscissa slope.
-/

namespace Branch
open Polynomial

variable {k : Type*} [Field k]

private theorem atMostFive (α b c d : k) (T : Finset k) (y : k → k)
    (hx : ∀ x ∈ T, x ≠ 0)
    (h₀ : ∀ x ∈ T, y x ^ 2 + x * y x - x ^ 3 = 0)
    (h₁ : ∀ x ∈ T, (α*x+c)*y x-b*x^2-d*x-1 = 0) : T.card ≤ 5 := by
  classical
  let z := fun x => y x / x
  have xz : ∀ x ∈ T, z x ^ 2 + z x = x := by
    intro x h
    apply mul_right_cancel₀ (pow_ne_zero 2 (hx x h))
    have yz : z x * x = y x := div_mul_cancel₀ _ (hx x h)
    calc
      _ = (z x * x)^2 + x * (z x * x) := by ring
      _ = x * x^2 := by rw [yz]; linear_combination h₀ x h
  have yz : ∀ x ∈ T, x * z x = y x := by
    intro x h
    rw [mul_comm]
    exact div_mul_cancel₀ _ (hx x h)
  let p : k[X] := (C α * (X^2 + X) + C c) * ((X^2 + X) * X)
    - C b * (X^2 + X)^2 - C d * (X^2 + X) - 1
  have pn : p ≠ 0 := by
    intro he
    have := congrArg (eval (0 : k)) he
    simp [p] at this
  have pd : p.natDegree ≤ 5 := by unfold p; compute_degree
  have pinj : Set.InjOn z ↑T := by
    intro x hx' a ha e
    exact (xz x hx').symm.trans (by rw [e, xz a ha])
  rw [← Finset.card_image_of_injOn pinj]
  apply le_trans _ pd
  apply card_le_degree_of_subset_roots
  intro u hu
  obtain ⟨x, h, rfl⟩ := Finset.mem_image.mp (Finset.mem_val.mp hu)
  apply (mem_roots pn).mpr
  simp [IsRoot, p, xz x h, yz x h, h₁ x h]

private theorem atMostTwo (α β c d e : k) (T : Finset k) (y : k → k)
    (hb : β ≠ 0)
    (h₁ : ∀ x ∈ T, (β+α*x+c)*y x-2*β*x^2-d*x-1 = 0)
    (h₂ : ∀ x ∈ T, α*β*y x-β^2*x-d*β+1-e = 0) : T.card ≤ 2 := by
  by_cases ha : α = 0
  · subst α
    let p : k[X] := C (-(β^2)) * X + C (1-e-d*β)
    have pn : p ≠ 0 := by
      intro he
      have := congrArg (fun q : k[X] => q.coeff 1) he
      simp only [p, coeff_add, coeff_C_mul, coeff_X, coeff_C, coeff_zero] at this
      simp [hb] at this
    have pd : p.natDegree ≤ 2 := by unfold p; compute_degree; decide
    apply le_trans _ pd
    apply card_le_degree_of_subset_roots
    intro x h
    apply (mem_roots pn).mpr
    simp only [IsRoot, p, eval_add, eval_mul, eval_C, eval_X]
    linear_combination h₂ x (Finset.mem_val.mp h)
  · let p : k[X] := C (-α*β^2) * X^2 + C ((β+c)*β^2 + α*(e-1)) * X
      + C ((β+c)*(d*β+e-1)-α*β)
    have pn : p ≠ 0 := by
      intro he
      have := congrArg (fun q : k[X] => q.coeff 2) he
      simp only [p, coeff_add, coeff_C_mul, coeff_X_pow, coeff_X, coeff_C, coeff_zero] at this
      simp [hb, ha] at this
    have pd : p.natDegree ≤ 2 := by unfold p; compute_degree
    apply le_trans _ pd
    apply card_le_degree_of_subset_roots
    intro x h
    apply (mem_roots pn).mpr
    simp only [IsRoot, p, eval_add, eval_mul, eval_C, eval_X, eval_pow]
    linear_combination α * β * h₁ x (Finset.mem_val.mp h)
      - (β+α*x+c) * h₂ x (Finset.mem_val.mp h)

/-- Seven is a uniform upper bound, with no characteristic restriction. -/
theorem atMostSeven (α b c d e : k) (T : Finset k) (y β : k → k)
    (hx : ∀ x ∈ T, x ≠ 0)
    (h₀ : ∀ x ∈ T, y x ^ 2 + x * y x - x ^ 3 = 0)
    (h₁ : ∀ x ∈ T, (β x+α*x+c)*y x-3*x^2*β x-b*x^2-d*x-1 = 0)
    (h₂ : ∀ x ∈ T, α*β x*y x-3*x*β x^2-2*b*x*β x-d*β x+1-e = 0)
    (h₃ : ∀ x ∈ T, β x^2*(β x+b) = 0) : T.card ≤ 7 := by
  classical
  let U := T.filter (fun x => β x = 0)
  let V := T.filter (fun x => ¬ β x = 0)
  have hu : U.card ≤ 5 := by
    apply atMostFive α b c d U y
    · exact fun x h => hx x (Finset.mem_filter.mp h).1
    · exact fun x h => h₀ x (Finset.mem_filter.mp h).1
    · intro x h
      obtain ⟨h, hb⟩ := Finset.mem_filter.mp h
      simpa [hb] using h₁ x h
  have ht : ∀ x ∈ V, β x = -b := by
    intro x h
    obtain ⟨h, hb⟩ := Finset.mem_filter.mp h
    exact eq_neg_of_add_eq_zero_left
      ((mul_eq_zero.mp (h₃ x h)).resolve_left (pow_ne_zero 2 hb))
  have hv : V.card ≤ 2 := by
    by_cases h : V.Nonempty
    · obtain ⟨x, hx'⟩ := h
      have hnb : -b ≠ 0 := (ht x hx') ▸ (Finset.mem_filter.mp hx').2
      apply atMostTwo α (-b) c d e V y hnb
      · intro t h
        have h' := h₁ t (Finset.mem_filter.mp h).1
        rw [ht t h] at h'
        linear_combination h'
      · intro t h
        have h' := h₂ t (Finset.mem_filter.mp h).1
        rw [ht t h] at h'
        linear_combination h'
    · simp [Finset.not_nonempty_iff_eq_empty.mp h]
  have hc : U.card + V.card = T.card := Finset.card_filter_add_card_filter_not _
  exact hc ▸ Nat.add_le_add hu hv

/-- Two consecutive orbit sums cannot both vanish in characteristic two,
even over a ring with zero divisors. -/
theorem someOrbitSurvives {R : Type*} [CommRing R] (two : (2:R) = 0)
    (a b A B : R) (sum : a + b = 1) (nz : A ≠ 0) :
    a*A + b*B ≠ 0 ∨ b*A + a*B ≠ 0 := by
  by_cases l : a*A + b*B = 0
  · right
    intro r
    have det : a^2-b^2=1 := by
      calc
        _ = (a+b)^2 := by linear_combination -(a*b+b^2) * two
        _ = 1 := by rw [sum, one_pow]
    apply nz
    linear_combination a * l - b * r - A * det
  · exact Or.inl l

#print axioms atMostSeven
#print axioms someOrbitSurvives
end Branch
