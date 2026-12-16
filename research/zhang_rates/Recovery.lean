import Mathlib.Algebra.Module.LinearMap.Defs
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.Module.BigOperators
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring

/-! Finite information and algebra lemmas used in endpoint.md and streaming.md. -/

namespace Recovery

/-- All 2^s endpoint outputs determine the input. If every output is
recovered from the same t jets of order K, count the possible records. -/
theorem shared {s t K : ℕ} {k : Type*} [Fintype k] [Nontrivial k]
    (outputs : ((Fin s → Bool) → k) → ((Fin s → Bool) → k))
    (unique : Function.Injective outputs)
    (jets : ((Fin s → Bool) → k) → (Fin t → Fin (K+1) → k))
    (readout : (Fin t → Fin (K+1) → k) → ((Fin s → Bool) → k))
    (ok : ∀ a, readout (jets a) = outputs a) :
    2^s ≤ t * (K+1) := by
  classical
  have inj : Function.Injective jets := by
    intro a b h
    apply unique
    rw [← ok, ← ok, h]
  have bound := Fintype.card_le_of_injective jets inj
  simp only [Fintype.card_fun, Fintype.card_bool, Fintype.card_fin] at bound
  rw [← pow_mul, mul_comm (K+1)] at bound
  exact (Nat.pow_le_pow_iff_right (Fintype.one_lt_card (α := k))).mp bound

/-- In a truncated coefficient vector the highest coefficient of a
complementary shift is the selected input coefficient. -/
def shift {R : Type*} [Zero R] (a : ℕ → R) (d i : ℕ) :=
  if d ≤ i then a (i - d) else 0

theorem scalar {R : Type*} [CommRing R] (K v : ℕ) (hv : v ≤ K) (a : ℕ → R)
    (first : ∀ i < v, a i = 0) :
    ∑ i ∈ Finset.range (K+1), shift a (K-v) i = a v := by
  rw [Finset.sum_eq_single_of_mem K (Finset.mem_range.mpr (by omega))]
  · have hh : K - (K - v) = v := by omega
    simp [shift, hh]
  · intro j hj ne
    have := Finset.mem_range.mp hj
    unfold shift
    split
    · exact first _ (by omega)
    · rfl

/-- Interpolation and applying any fixed linear functional commute with
clearing the common denominator. No unit hypothesis is imposed on D. -/
theorem accumulate {R A : Type*} [CommRing R] [AddCommGroup A] [Module R A]
    {ι : Type*} [Fintype ι] (F : A →ₗ[R] R) (L : ι → A) (samples : ι → R)
    (D : R) (canon : A)
    (cleared : ∑ i, samples i • L i = D • canon) :
    ∑ i, samples i * F (L i) = D * F canon := by
  simpa only [map_sum, map_smul, smul_eq_mul] using congrArg F cleared

#print axioms shared
#print axioms scalar
#print axioms accumulate
end Recovery
