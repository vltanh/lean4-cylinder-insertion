module

public import CylinderInsertion.QuaternionCharts
import Mathlib.Tactic

@[expose] public section

open scoped Matrix

namespace CylinderInsertion

noncomputable def octagonFoot : Fin 8 → Vec :=
  let s := Real.sqrt 2 / 2
  ![![0, 1, 0], ![-s, s, 0], ![-1, 0, 0], ![-s, -s, 0],
    ![0, -1, 0], ![s, -s, 0], ![1, 0, 0], ![s, s, 0]]

theorem octagon_foot_unit (i : Fin 8) : sqNorm (octagonFoot i) = 1 := by
  have hs : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  fin_cases i <;> norm_num [octagonFoot, sqNorm, dotProduct, Fin.sum_univ_three] <;> nlinarith

noncomputable def octagonFrame (i : Fin 8) : TangentFrame :=
  ⟨octagonFoot i, refDir, octagon_foot_unit i,
    by norm_num [refDir, sqNorm, dotProduct, Fin.sum_univ_three],
    by fin_cases i <;> norm_num [octagonFoot, refDir, dotProduct, Fin.sum_univ_three]⟩

/-- The regular parallel octagon attains the normalized insertion clearance. -/
theorem octagon_clearance :
    Pairwise (fun i j => ClearanceSq (octagonFrame i).foot (octagonFrame i).direction
      (octagonFrame j).foot (octagonFrame j).direction (2 - Real.sqrt 2)) := by
  intro i j hne
  let a := octagonFrame i
  let b := octagonFrame j
  change ClearanceSq a.foot a.direction b.foot b.direction (2 - Real.sqrt 2)
  rw [clearanceSq_iff_polynomial a.direction_unit b.direction_unit a.perpendicular b.perpendicular]
  have hs : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hpos := Real.sqrt_nonneg 2
  have hle : Real.sqrt 2 ≤ 2 := by nlinarith
  refine ⟨?_, ?_⟩
  · change 2 - Real.sqrt 2 ≤ sqNorm (octagonFoot i - octagonFoot j)
    fin_cases i <;> fin_cases j <;> try exact (hne rfl).elim
    all_goals norm_num [octagonFoot, sqNorm, dotProduct, Fin.sum_univ_three, Pi.sub_apply]
    all_goals nlinarith
  · norm_num [a, b, octagonFrame, refDir, sqNorm, cross_apply, dotProduct, Fin.sum_univ_three]

/-- Adjacent octagon axes have squared distance exactly `2 - √2`. -/
theorem octagon_adjacent_chord : sqNorm (octagonFoot 0 - octagonFoot 1) = 2 - Real.sqrt 2 := by
  have hs : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  norm_num [octagonFoot, sqNorm, dotProduct, Fin.sum_univ_three, Pi.sub_apply]
  nlinarith

theorem octagon_tubes : ∀ i j : Fin 8, i < j →
    TubeInteriorsDisjoint ((1 + octagonRadius) • (octagonFrame i).foot) (octagonFrame i).direction
      ((1 + octagonRadius) • (octagonFrame j).foot) (octagonFrame j).direction octagonRadius := by
  apply (octagon_family_iff octagonFrame).mpr
  intro i j hij
  exact (clearanceSq_iff_polynomial (octagonFrame i).direction_unit (octagonFrame j).direction_unit
    (octagonFrame i).perpendicular (octagonFrame j).perpendicular).mp (octagon_clearance (ne_of_lt hij))

end CylinderInsertion
