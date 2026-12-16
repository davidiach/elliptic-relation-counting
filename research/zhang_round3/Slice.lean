import Mathlib.Tactic.Abel
import Mathlib.Data.Finset.Image
import Mathlib.Data.Finset.Max
import Mathlib.Algebra.Group.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The wide constant-energy slice and the finite-support part of the
difference argument. No cost or assumption on a solver is formalized. -/
namespace Slice

theorem wide {b l : ℤ} (hb : 0 < b) (hl : 2 ≤ l) (w : ℤ) :
    (if 2*w-b < 0 then (1:ℤ) else 0) - (if w-b*l < 0 then 1 else 0) =
      if (b+1)/2 ≤ w ∧ w < b*l then -1 else 0 := by
  have h := mul_le_mul_of_nonneg_left hl hb.le
  split_ifs <;> omega

theorem energy (w b l : ℤ) :
    l*(l-1) + 0*(0+1) + 2*0*(w-b*l) = l*(l-1) := by ring

variable {ι A : Type*} [AddCommGroup A]

def diff (h : ι → ℤ) (f : (ι → ℤ) → A) (z : ι → ℤ) : A := f (z+h)-f z

theorem commute (h k : ι → ℤ) (f : (ι → ℤ) → A) :
    diff h (diff k f) = diff k (diff h f) := by
  funext z
  simp only [diff, add_assoc z, add_comm k h]
  abel

theorem supportStep (h : ι → ℤ) (f : (ι → ℤ) → A)
    (S : Finset (ι → ℤ)) (cover : ∀ z, f z ≠ 0 → z ∈ S) :
    ∃ T : Finset (ι → ℤ), ∀ z, diff h f z ≠ 0 → z ∈ T := by
  classical
  refine ⟨S ∪ S.image (fun z => z-h), ?_⟩
  intro z hz
  by_cases a : f z = 0
  · have hn : f (z+h) ≠ 0 := by
      intro contra
      apply hz
      simp [diff, contra, a]
    exact Finset.mem_union.mpr (Or.inr (Finset.mem_image.mpr
      ⟨z+h,cover _ hn,add_sub_cancel_right _ _⟩))
  · exact Finset.mem_union.mpr (Or.inl (cover _ a))

theorem injectZero (h : ι → ℤ) (hn : h ≠ 0) (f : (ι → ℤ) → A)
    (S : Finset (ι → ℤ)) (cover : ∀ z, f z ≠ 0 → z ∈ S)
    (kill : diff h f = 0) : f = 0 := by
  classical
  obtain ⟨i,hi⟩ : ∃ i, h i ≠ 0 := by
    by_contra! contra
    exact hn (funext contra)
  let T := S.filter (fun z => f z ≠ 0)
  by_contra hf
  have ex : T.Nonempty := by
    obtain ⟨z,hz⟩ : ∃ z, f z ≠ 0 := by
      by_contra! contra
      exact hf (funext contra)
    exact ⟨z,Finset.mem_filter.mpr ⟨cover _ hz,hz⟩⟩
  obtain ⟨x,hx,maximal⟩ := Finset.exists_max_image T (fun z => z i*h i) ex
  have fe : f (x+h) = f x := sub_eq_zero.mp (congrFun kill x)
  have nx := (Finset.mem_filter.mp hx).2
  have nn : f (x+h) ≠ 0 := fe.symm ▸ nx
  have le := maximal (x+h) (Finset.mem_filter.mpr ⟨cover _ nn,nn⟩)
  simp only [Pi.add_apply] at le
  nlinarith [sq_pos_of_ne_zero hi]

#print axioms wide
#print axioms supportStep
#print axioms commute
#print axioms injectZero
end Slice
