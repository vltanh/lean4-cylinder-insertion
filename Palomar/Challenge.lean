module

public import Mathlib

/-!
# Lower bounds for cylinders tangent to the unit ball

A normalized axis is a line with a unit foot perpendicular to its unit direction.
For radius `r ≥ 0`, dilation by `1 + r` places the cylinder at tangency to the unit
ball. Disjoint interiors require squared distance at least `(2*r/(1+r))^2`
between every pair of points on distinct normalized axes. The quantity `R n`
is the supremum of all feasible radii for `n` cylinders.

The results give a power bound at each positive depth, bounds above the limiting
exponent, a rational power bound, the endpoint bound with its logarithmic loss,
divergence of the rescaled radius, and a strict lower bound for eight cylinders.
-/

@[expose] public noncomputable section

namespace CylinderPacking.Asymptotic

-- BEGIN SHARED DEFINITIONS
abbrev V := ℝ × ℝ × ℝ

def dot (x y : V) : ℝ := x.1 * y.1 + x.2.1 * y.2.1 + x.2.2 * y.2.2

structure Axis where
  foot : V
  dir : V

def Tangent (a : Axis) : Prop :=
  dot a.foot a.foot = 1 ∧ dot a.dir a.dir = 1 ∧ dot a.foot a.dir = 0

def atParam (a : Axis) (t : ℝ) : V :=
  (a.foot.1 + t * a.dir.1, a.foot.2.1 + t * a.dir.2.1, a.foot.2.2 + t * a.dir.2.2)

def Separated (a b : Axis) (d : ℝ) : Prop :=
  ∀ t u : ℝ, let z := atParam a t - atParam b u; d ^ 2 ≤ dot z z

def HasClearance (n : ℕ) (d : ℝ) : Prop :=
  ∃ a : Fin n → Axis, (∀ i, Tangent (a i)) ∧
    ∀ i j, i ≠ j → Separated (a i) (a j) d

/-- Dilation of normalized axes by 1+r gives cylinder axes at distance 1+r
from the origin. The required normalized clearance is therefore 2r/(1+r). -/
def Radii (n : ℕ) : Set ℝ := {r | 0 ≤ r ∧ HasClearance n (2 * r / (1 + r))}
/-- The supremum of feasible cylinder radii. -/
def R (n : ℕ) : ℝ := sSup (Radii n)

-- END SHARED DEFINITIONS

end CylinderPacking.Asymptotic

open Filter CylinderPacking.Asymptotic

namespace CylinderPacking.Palomar

/-- The exponent obtained by a packing of any fixed positive depth. -/
theorem fixed_depth (L : ℕ) (hL : 0 < L) :
    ∃ C : ℝ, 0 < C ∧ ∀ᶠ n : ℕ in atTop,
      C * (n : ℝ) ^ (-(21 / (21 + 5 * (Real.log 14 / Real.log 91) *
        (1 - (1 / 5 : ℝ) ^ L)))) ≤ R n := by
  sorry

/-- A power bound for each exponent strictly above the construction's limit. -/
theorem above_endpoint (q : ℝ) (hq : 21 / (21 + 5 * (Real.log 14 / Real.log 91)) < q) :
    ∃ C : ℝ, 0 < C ∧ ∀ᶠ n : ℕ in atTop, C * (n : ℝ) ^ (-q) ≤ R n := by
  sorry

/-- The lower bound with the rational exponent 22/25. -/
theorem rational_exponent :
    ∃ C : ℝ, 0 < C ∧ ∀ᶠ n : ℕ in atTop, C * (n : ℝ) ^ (-(22 / 25 : ℝ)) ≤ R n := by
  sorry

/-- The limiting exponent, with its explicit logarithmic loss. -/
theorem endpoint_with_log :
    let q : ℝ := 21 / (21 + 5 * (Real.log 14 / Real.log 91))
    let D : ℝ := Real.log ((91 : ℝ) * 14 ^ 5) / Real.log 5
    ∃ C : ℝ, 0 < C ∧ ∀ᶠ n : ℕ in atTop,
      C * (n : ℝ) ^ (-q) * (Real.log (n : ℝ)) ^ (-(D * q)) ≤ R n := by
  sorry

/-- Problem 13.3 of Matić, Radoičić and Spomer. -/
theorem scaled_radius_diverges : Tendsto (fun n : ℕ => (n : ℝ) * R n) atTop atTop := by
  sorry

/-- An exact strict lower bound for the eight-cylinder expansion radius. -/
theorem eight_radius : (70667445568 / 100000000000 : ℝ) < R 8 := by
  sorry

end CylinderPacking.Palomar
