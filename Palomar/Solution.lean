module

public import CylinderPacking.EightWitness
public import CylinderPacking.Endpoint

/-! Cylinder packing bounds proved in the library. -/

public noncomputable section

open Filter CylinderPacking.Asymptotic

namespace CylinderPacking.Palomar

/-- The exponent obtained by a packing of any fixed positive depth. -/
theorem fixed_depth (L : ℕ) (hL : 0 < L) :
    ∃ C : ℝ, 0 < C ∧ ∀ᶠ n : ℕ in atTop,
      C * (n : ℝ) ^ (-(21 / (21 + 5 * (Real.log 14 / Real.log 91) *
        (1 - (1 / 5 : ℝ) ^ L)))) ≤ R n := by
  exact Asymptotic.Multiscale.nested_radius L hL

/-- A power bound for each exponent strictly above the construction's limit. -/
theorem above_endpoint (q : ℝ) (hq : 21 / (21 + 5 * (Real.log 14 / Real.log 91)) < q) :
    ∃ C : ℝ, 0 < C ∧ ∀ᶠ n : ℕ in atTop, C * (n : ℝ) ^ (-q) ≤ R n := by
  exact Asymptotic.Multiscale.all_exponents q hq

/-- The lower bound with the rational exponent 22/25. -/
theorem rational_exponent :
    ∃ C : ℝ, 0 < C ∧ ∀ᶠ n : ℕ in atTop, C * (n : ℝ) ^ (-(22 / 25 : ℝ)) ≤ R n := by
  exact Asymptotic.Multiscale.radius_twenty_two_twenty_fifths

/-- The limiting exponent, with its explicit logarithmic loss. -/
theorem endpoint_with_log :
    let q : ℝ := 21 / (21 + 5 * (Real.log 14 / Real.log 91))
    let D : ℝ := Real.log ((91 : ℝ) * 14 ^ 5) / Real.log 5
    ∃ C : ℝ, 0 < C ∧ ∀ᶠ n : ℕ in atTop,
      C * (n : ℝ) ^ (-q) * (Real.log (n : ℝ)) ^ (-(D * q)) ≤ R n := by
  exact Asymptotic.Multiscale.radius_endpoint_with_log

/-- Problem 13.3 of Matić, Radoičić and Spomer. -/
theorem scaled_radius_diverges : Tendsto (fun n : ℕ => (n : ℝ) * R n) atTop atTop := by
  exact Asymptotic.problem_13_3

/-- An exact strict lower bound for the eight-cylinder expansion radius. -/
theorem eight_radius : (70667445568 / 100000000000 : ℝ) < R 8 := by
  exact CylinderPacking.EightWitness.eight_radius

end CylinderPacking.Palomar
