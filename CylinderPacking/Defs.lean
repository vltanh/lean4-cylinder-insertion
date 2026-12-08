module

public import Mathlib

/-! Normalized tangent axes and feasible radii for cylinders about the unit ball. -/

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
