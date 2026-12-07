module

public import Mathlib.Algebra.BigOperators.Ring.Finset
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic

@[expose] public section

namespace CylinderInsertion

def bernsteinBasis (n k : ℕ) (x : ℝ) : ℝ := (n.choose k : ℝ) * x^k * (1-x)^(n-k)

theorem bernsteinBasis_nonneg (n k : ℕ) {x : ℝ} (hx0 : 0 ≤ x) (hx1 : x ≤ 1) :
    0 ≤ bernsteinBasis n k x := by
  unfold bernsteinBasis
  have hx' : 0 ≤ 1 - x := sub_nonneg.mpr hx1
  positivity

theorem sum_bernsteinBasis (n : ℕ) (x : ℝ) :
    ∑ k ∈ Finset.range (n+1), bernsteinBasis n k x = 1 := by
  simpa [bernsteinBasis, mul_assoc, mul_comm, mul_left_comm] using (add_pow x (1-x) n).symm

/-- Each Bernstein coefficient upper bound is an upper bound on the polynomial
over the closed unit interval. -/
theorem bernstein_upper (n : ℕ) {x bound : ℝ} (hx0 : 0 ≤ x) (hx1 : x ≤ 1)
    (coeff : ℕ → ℝ) (h : ∀ k ∈ Finset.range (n+1), coeff k ≤ bound) :
    ∑ k ∈ Finset.range (n+1), coeff k * bernsteinBasis n k x ≤ bound := by
  calc
    _ ≤ ∑ k ∈ Finset.range (n+1), bound * bernsteinBasis n k x :=
      Finset.sum_le_sum (fun k hk => mul_le_mul_of_nonneg_right (h k hk) (bernsteinBasis_nonneg n k hx0 hx1))
    _ = bound := by rw [← Finset.mul_sum, sum_bernsteinBasis, mul_one]

/-- The same bound applies to a tensor Bernstein polynomial over a closed box
in local coordinates, including points on chart boundaries. -/
theorem tensor_bernstein_upper {ι : Type*} [Fintype ι] [DecidableEq ι] (degree : ι → ℕ)
    (point : ι → ℝ) (h0 : ∀ i, 0 ≤ point i) (h1 : ∀ i, point i ≤ 1)
    (coeff : ((i : ι) → Fin (degree i + 1)) → ℝ) (bound : ℝ) (h : ∀ k, coeff k ≤ bound) :
    ∑ k, coeff k * ∏ i, bernsteinBasis (degree i) (k i) (point i) ≤ bound := by
  have hsum : ∑ k : (i : ι) → Fin (degree i + 1), ∏ i, bernsteinBasis (degree i) (k i) (point i) = 1 := by
    let basis (i : ι) (k : Fin (degree i + 1)) := bernsteinBasis (degree i) k (point i)
    refine (Fintype.prod_sum basis).symm.trans ?_
    have axis (i : ι) : ∑ k : Fin (degree i + 1), bernsteinBasis (degree i) k (point i) = 1 := by
      exact (Fin.sum_univ_eq_sum_range (fun k => bernsteinBasis (degree i) k (point i)) _).trans
        (sum_bernsteinBasis _ _)
    simp only [basis, axis, Finset.prod_const_one]
  calc
    _ ≤ ∑ k : (i : ι) → Fin (degree i + 1), bound * ∏ i, bernsteinBasis (degree i) (k i) (point i) := by
      apply Finset.sum_le_sum
      intro k _
      apply mul_le_mul_of_nonneg_right (h k)
      exact Finset.prod_nonneg fun i _ => bernsteinBasis_nonneg _ _ (h0 i) (h1 i)
    _ = bound := by rw [← Finset.mul_sum, hsum, mul_one]

end CylinderInsertion
