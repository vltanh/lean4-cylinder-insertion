module

import CylinderInsertion.ExactModel
import Mathlib.Tactic

open scoped Matrix

namespace CylinderInsertion

-- Distinct parallel axes attain their foot chord.
example : ClearanceSq ![1, 0, 0] ![0, 0, 1] ![0, 1, 0] ![0, 0, 1] 2 := by
  apply (clearanceSq_iff_polynomial ?_ ?_ ?_ ?_).mpr <;>
    norm_num [PolynomialClearanceSq, sqNorm, cross_apply, dotProduct, Fin.sum_univ_three]

-- Reversing the direction of a parallel axis preserves the equality case.
example : ClearanceSq ![1, 0, 0] ![0, 0, 1] ![0, 1, 0] ![0, 0, -1] 2 := by
  apply (clearanceSq_iff_polynomial ?_ ?_ ?_ ?_).mpr <;>
    norm_num [PolynomialClearanceSq, sqNorm, cross_apply, dotProduct, Fin.sum_univ_three]

-- The closest points of skew axes need not be their feet.
example : ClearanceSq ![0, 0, 1] ![1, 0, 0] ![0, 1, 0] ![0, 0, 1] 1 := by
  apply (clearanceSq_iff_polynomial ?_ ?_ ?_ ?_).mpr <;>
    norm_num [PolynomialClearanceSq, sqNorm, cross_apply, dotProduct, Fin.sum_univ_three]

-- A near-parallel pair with a small cross product can still attain clearance two.
example : ClearanceSq ![0, 1, 0] ![0, 0, 1] ![0, -1, 0] ![40 / 401, 0, 399 / 401] 4 := by
  apply (clearanceSq_iff_polynomial ?_ ?_ ?_ ?_).mpr <;>
    norm_num [PolynomialClearanceSq, sqNorm, cross_apply, dotProduct, Fin.sum_univ_three]

-- Near-parallel intersecting lines can have widely separated feet.
example : ¬ ClearanceSq ![1, 0, 0] ![0, 0, 1]
    ![-9999 / 10001, 0, 200 / 10001] ![200 / 10001, 0, 9999 / 10001] 1 := by
  rw [clearanceSq_iff_polynomial] <;>
    norm_num [PolynomialClearanceSq, sqNorm, cross_apply, dotProduct, Fin.sum_univ_three]

end CylinderInsertion
