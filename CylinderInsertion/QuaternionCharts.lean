module

public import CylinderInsertion.ExactModel
import Mathlib.Tactic

@[expose] public section

open scoped Matrix

namespace CylinderInsertion

abbrev RotQuat := Fin 4 → ℝ

def quatSq (q : RotQuat) : ℝ := q 0 ^ 2 + q 1 ^ 2 + q 2 ^ 2 + q 3 ^ 2

def quatFootNum (q : RotQuat) : Vec :=
  ![2 * (q 1 * q 2 - q 0 * q 3), q 0 ^ 2 - q 1 ^ 2 + q 2 ^ 2 - q 3 ^ 2,
    2 * (q 2 * q 3 + q 0 * q 1)]

def quatDirNum (q : RotQuat) : Vec :=
  ![2 * (q 1 * q 3 + q 0 * q 2), 2 * (q 2 * q 3 - q 0 * q 1),
    q 0 ^ 2 - q 1 ^ 2 - q 2 ^ 2 + q 3 ^ 2]

theorem quat_sq_pos {q : RotQuat} (hq : q ≠ 0) : 0 < quatSq q := by
  by_contra! h
  apply hq
  unfold quatSq at h
  have h0 : q 0 ^ 2 = 0 := by nlinarith [sq_nonneg (q 1), sq_nonneg (q 2), sq_nonneg (q 3)]
  have h1 : q 1 ^ 2 = 0 := by nlinarith [sq_nonneg (q 0), sq_nonneg (q 2), sq_nonneg (q 3)]
  have h2 : q 2 ^ 2 = 0 := by nlinarith [sq_nonneg (q 0), sq_nonneg (q 1), sq_nonneg (q 3)]
  have h3 : q 3 ^ 2 = 0 := by nlinarith [sq_nonneg (q 0), sq_nonneg (q 1), sq_nonneg (q 2)]
  funext i
  fin_cases i
  · exact (sq_eq_zero_iff).mp h0
  · exact (sq_eq_zero_iff).mp h1
  · exact (sq_eq_zero_iff).mp h2
  · exact (sq_eq_zero_iff).mp h3

theorem quat_num_orthogonal (q : RotQuat) :
    sqNorm (quatFootNum q) = quatSq q ^ 2 ∧
    sqNorm (quatDirNum q) = quatSq q ^ 2 ∧ quatFootNum q ⬝ᵥ quatDirNum q = 0 := by
  refine ⟨?_, ?_, ?_⟩ <;>
    simp [sqNorm, dotProduct, Fin.sum_univ_three, quatFootNum, quatDirNum, quatSq] <;> ring

/-- The second and third rotation columns give a unit tangent frame. -/
noncomputable def frameOfQuat (q : RotQuat) (hq : q ≠ 0) : TangentFrame := by
  have hs := (quat_sq_pos hq).ne'
  obtain ⟨hp, hu, hperp⟩ := quat_num_orthogonal q
  refine ⟨(quatSq q)⁻¹ • quatFootNum q, (quatSq q)⁻¹ • quatDirNum q, ?_, ?_, ?_⟩
  · simp only [sqNorm, smul_dotProduct, dotProduct_smul, smul_eq_mul]
    rw [show quatFootNum q ⬝ᵥ quatFootNum q = quatSq q ^ 2 from hp]
    field_simp
  · simp only [sqNorm, smul_dotProduct, dotProduct_smul, smul_eq_mul]
    rw [show quatDirNum q ⬝ᵥ quatDirNum q = quatSq q ^ 2 from hu]
    field_simp
  · simp [smul_dotProduct, dotProduct_smul, hperp]

def InQuaternionChart (i : Fin 4) (q : RotQuat) : Prop :=
  q i = 1 ∧ ∀ j, |q j| ≤ 1

/-- Choosing a maximal coordinate gives a representative in a closed chart cube. -/
theorem nonzero_quat_has_chart (q : RotQuat) (hq : q ≠ 0) :
    ∃ i : Fin 4, q i ≠ 0 ∧ InQuaternionChart i (fun j => q j / q i) := by
  obtain ⟨i, _, hi⟩ := Finset.exists_max_image Finset.univ (fun j => |q j|) Finset.univ_nonempty
  have hi' : ∀ j, |q j| ≤ |q i| := fun j => hi j (Finset.mem_univ j)
  have hn : q i ≠ 0 := by
    intro hz
    apply hq
    funext j
    have hj := hi' j
    simp [hz] at hj
    simpa using hj
  refine ⟨i, hn, div_self hn, fun j => ?_⟩
  rw [abs_div]
  exact (div_le_one (abs_pos.mpr hn)).mpr (hi' j)

/-- Both rotation columns are unchanged when the quaternion is divided by a nonzero scalar. -/
theorem frameOfQuat_div (q : RotQuat) (hq : q ≠ 0) (s : ℝ) (hs : s ≠ 0)
    (hscaled : (fun i => q i / s) ≠ 0) :
    (frameOfQuat (fun i => q i / s) hscaled).foot = (frameOfQuat q hq).foot ∧
    (frameOfQuat (fun i => q i / s) hscaled).direction = (frameOfQuat q hq).direction := by
  have h : quatSq (fun i => q i / s) = quatSq q / s^2 := by
    simp only [quatSq]
    field_simp
  have hq' := (quat_sq_pos hq).ne'
  constructor <;> funext j <;> fin_cases j <;>
    simp [frameOfQuat, h, quatFootNum, quatDirNum] <;> field_simp

/-- A half-turn about the reference foot reverses the line's orientation. -/
def quatReverse (q : RotQuat) : RotQuat := ![-q 2, -q 3, q 0, q 1]

theorem quat_reverse_columns (q : RotQuat) :
    quatSq (quatReverse q) = quatSq q ∧
    quatFootNum (quatReverse q) = quatFootNum q ∧ quatDirNum (quatReverse q) = -quatDirNum q := by
  refine ⟨?_, ?_, ?_⟩
  · simp [quatSq, quatReverse]
    ring
  · funext i
    fin_cases i <;> simp [quatFootNum, quatReverse] <;> ring
  · funext i
    fin_cases i <;> simp [quatDirNum, quatReverse] <;> ring

def quatTransverseNum (q : RotQuat) : Vec :=
  ![q 0 ^ 2 + q 1 ^ 2 - q 2 ^ 2 - q 3 ^ 2, 2 * (q 1 * q 2 + q 0 * q 3),
    2 * (q 1 * q 3 - q 0 * q 2)]

def quatMul (q r : RotQuat) : RotQuat :=
  ![q 0 * r 0 - q 1 * r 1 - q 2 * r 2 - q 3 * r 3,
    q 0 * r 1 + q 1 * r 0 + q 2 * r 3 - q 3 * r 2,
    q 0 * r 2 - q 1 * r 3 + q 2 * r 0 + q 3 * r 1,
    q 0 * r 3 + q 1 * r 2 - q 2 * r 1 + q 3 * r 0]

def quatConj (q : RotQuat) : RotQuat := ![q 0, -q 1, -q 2, -q 3]

theorem quat_sq_mul (q r : RotQuat) : quatSq (quatMul q r) = quatSq q * quatSq r := by
  simp [quatSq, quatMul]
  ring

theorem quat_mul_ne_zero {q r : RotQuat} (hq : q ≠ 0) (hr : r ≠ 0) : quatMul q r ≠ 0 := by
  have hs := mul_pos (quat_sq_pos hq) (quat_sq_pos hr)
  intro h
  rw [← quat_sq_mul, h] at hs
  simp [quatSq] at hs

def quatActNum (q : RotQuat) (v : Vec) : Vec := fun i =>
  v 0 * quatTransverseNum q i + v 1 * quatFootNum q i + v 2 * quatDirNum q i

noncomputable def quatAct (q : RotQuat) (v : Vec) : Vec := fun i => quatActNum q v i / quatSq q

theorem quat_act_dot {q : RotQuat} (hq : q ≠ 0) (v w : Vec) :
    quatAct q v ⬝ᵥ quatAct q w = v ⬝ᵥ w := by
  have hs := (quat_sq_pos hq).ne'
  simp only [quatAct, dotProduct, Fin.sum_univ_three]
  field_simp
  simp [quatActNum, quatTransverseNum, quatFootNum, quatDirNum, quatSq]
  ring

theorem quat_act_mul {q r : RotQuat} (hq : q ≠ 0) (hr : r ≠ 0) (v : Vec) :
    quatAct (quatMul q r) v = quatAct q (quatAct r v) := by
  have hs := (quat_sq_pos hq).ne'
  have ht := (quat_sq_pos hr).ne'
  funext i
  simp only [quatAct, quat_sq_mul]
  conv_rhs => unfold quatActNum
  simp only [quatAct]
  field_simp
  fin_cases i <;> simp [quatActNum, quatMul, quatTransverseNum, quatFootNum, quatDirNum] <;> ring

theorem quat_conj_ne_zero {q : RotQuat} (hq : q ≠ 0) : quatConj q ≠ 0 := by
  intro h
  apply hq
  funext i
  fin_cases i
  · simpa [quatConj] using congrFun h 0
  · simpa [quatConj] using congrFun h 1
  · simpa [quatConj] using congrFun h 2
  · simpa [quatConj] using congrFun h 3

theorem quat_mul_conj (q : RotQuat) : quatMul q (quatConj q) = ![quatSq q, 0, 0, 0] := by
  funext i
  fin_cases i <;> simp [quatMul, quatConj, quatSq] <;> ring

theorem quat_act_scalar (s : ℝ) (hs : s ≠ 0) (v : Vec) : quatAct ![s, 0, 0, 0] v = v := by
  funext i
  fin_cases i <;>
    simp [quatAct, quatActNum, quatSq, quatTransverseNum, quatFootNum, quatDirNum] <;> field_simp

theorem quat_act_conj {q : RotQuat} (hq : q ≠ 0) (v : Vec) : quatAct q (quatAct (quatConj q) v) = v := by
  rw [← quat_act_mul hq (quat_conj_ne_zero hq), quat_mul_conj, quat_act_scalar _ (quat_sq_pos hq).ne']

def refFoot : Vec := ![0, 1, 0]
def refDir : Vec := ![0, 0, 1]

theorem quat_act_foot {q : RotQuat} (hq : q ≠ 0) : quatAct q refFoot = (frameOfQuat q hq).foot := by
  funext i
  simp [quatAct, quatActNum, refFoot, frameOfQuat, div_eq_inv_mul]

theorem quat_act_direction {q : RotQuat} (hq : q ≠ 0) :
    quatAct q refDir = (frameOfQuat q hq).direction := by
  funext i
  simp [quatAct, quatActNum, refDir, frameOfQuat, div_eq_inv_mul]

private theorem exists_quat_of_direction (v : Vec) (hv : sqNorm v = 1) :
    ∃ q : RotQuat, q ≠ 0 ∧ quatAct q refDir = v := by
  simp only [sqNorm, dotProduct, Fin.sum_univ_three] at hv
  by_cases hz : v 2 = -1
  · have h0 : v 0 = 0 := by nlinarith [sq_nonneg (v 1)]
    have h1 : v 1 = 0 := by nlinarith [sq_nonneg (v 0)]
    refine ⟨![0, 1, 0, 0], ?_, ?_⟩
    · intro h
      have h' := congrFun h 1
      norm_num at h'
    · funext i
      fin_cases i <;> norm_num [quatAct, quatActNum, refDir, quatDirNum, quatSq, h0, h1, hz]
  · let q : RotQuat := ![1 + v 2, -v 1, v 0, 0]
    have hn : 1 + v 2 ≠ 0 := fun h => hz (by linarith)
    have hs : quatSq q = 2 * (1 + v 2) := by
      simp [quatSq, q]
      nlinarith
    refine ⟨q, ?_, ?_⟩
    · intro h
      apply hn
      simpa [q] using congrFun h 0
    · funext i
      fin_cases i
      all_goals simp [quatAct, quatActNum, refDir, quatDirNum, hs, q]
      all_goals field_simp
      nlinarith

private theorem exists_quat_about_direction (v : Vec) (hv : sqNorm v = 1) (hz : v 2 = 0) :
    ∃ r : RotQuat, r ≠ 0 ∧ quatAct r refFoot = v ∧ quatAct r refDir = refDir := by
  simp only [sqNorm, dotProduct, Fin.sum_univ_three, hz, mul_zero, add_zero] at hv
  by_cases hy : v 1 = -1
  · have h0 : v 0 = 0 := by nlinarith
    refine ⟨![0, 0, 0, 1], ?_, ?_, ?_⟩
    · intro h
      have h' := congrFun h 3
      norm_num at h'
    · funext i
      fin_cases i <;> norm_num [quatAct, quatActNum, refFoot, quatFootNum, quatSq, h0, hy, hz]
    · funext i
      fin_cases i <;> norm_num [quatAct, quatActNum, refDir, quatDirNum, quatSq]
  · let r : RotQuat := ![1 + v 1, 0, 0, -v 0]
    have hn : 1 + v 1 ≠ 0 := fun h => hy (by linarith)
    have hs : quatSq r = 2 * (1 + v 1) := by
      simp [quatSq, r]
      nlinarith
    refine ⟨r, ?_, ?_, ?_⟩
    · intro h
      apply hn
      simpa [r] using congrFun h 0
    · funext i
      fin_cases i
      all_goals simp [quatAct, quatActNum, refFoot, quatFootNum, hs, r, hz]
      all_goals field_simp
      nlinarith
    · funext i
      fin_cases i
      all_goals simp [quatAct, quatActNum, refDir, quatDirNum, hs, r]
      field_simp
      nlinarith

/-- Every oriented tangent frame arises from a nonzero rotation quaternion. -/
theorem exists_quat_of_frame (f : TangentFrame) :
    ∃ (q : RotQuat) (hq : q ≠ 0),
      (frameOfQuat q hq).foot = f.foot ∧ (frameOfQuat q hq).direction = f.direction := by
  obtain ⟨q, hq, hqdir⟩ := exists_quat_of_direction f.direction f.direction_unit
  let v := quatAct (quatConj q) f.foot
  have hv : sqNorm v = 1 := by
    unfold v sqNorm
    rw [quat_act_dot (quat_conj_ne_zero hq)]
    exact f.foot_unit
  have hz : v 2 = 0 := by
    have h := quat_act_dot hq v refDir
    rw [show quatAct q v = f.foot from quat_act_conj hq _, hqdir, f.perpendicular] at h
    simpa [dotProduct, Fin.sum_univ_three, refDir] using h.symm
  obtain ⟨r, hr, hrf, hru⟩ := exists_quat_about_direction v hv hz
  have hqr := quat_mul_ne_zero hq hr
  refine ⟨quatMul q r, hqr, ?_, ?_⟩
  · rw [← quat_act_foot hqr, quat_act_mul hq hr, hrf]
    exact quat_act_conj hq f.foot
  · rw [← quat_act_direction hqr, quat_act_mul hq hr, hru, hqdir]

/-- The closed quaternion charts cover the full normalized tangent-frame space. -/
theorem frame_has_chart (f : TangentFrame) :
    ∃ (i : Fin 4) (q : RotQuat) (hq : q ≠ 0), InQuaternionChart i q ∧
      (frameOfQuat q hq).foot = f.foot ∧ (frameOfQuat q hq).direction = f.direction := by
  obtain ⟨q, hq, hp, hu⟩ := exists_quat_of_frame f
  obtain ⟨i, hi, hchart⟩ := nonzero_quat_has_chart q hq
  have hn : (fun j => q j / q i) ≠ 0 := by
    intro h
    have h' := congrFun h i
    simp [hi] at h'
  obtain ⟨hp', hu'⟩ := frameOfQuat_div q hq (q i) hi hn
  exact ⟨i, _, hn, hchart, hp'.trans hp, hu'.trans hu⟩

noncomputable def quatLinear (q : RotQuat) : Vec →ₗ[ℝ] Vec where
  toFun := quatAct q
  map_add' := by
    intro v w
    funext i
    simp [quatAct, quatActNum, Pi.add_apply]
    ring
  map_smul' := by
    intro c v
    funext i
    simp [quatAct, quatActNum]
    ring

theorem quat_act_clearance {q : RotQuat} (hq : q ≠ 0)
    (p u r v : Vec) (t : ℝ) :
    ClearanceSq (quatAct q p) (quatAct q u) (quatAct q r) (quatAct q v) t ↔
      ClearanceSq p u r v t := by
  have heq (a b : ℝ) :
      quatAct q p - quatAct q r + (a • quatAct q u - b • quatAct q v) =
        quatAct q (p - r + (a • u - b • v)) := by
    change quatLinear q p - quatLinear q r + (a • quatLinear q u - b • quatLinear q v) = _
    change _ = quatLinear q (p - r + (a • u - b • v))
    rw [map_add, map_sub, map_sub, map_smul, map_smul]
  unfold ClearanceSq
  simp only [heq, sqNorm, quat_act_dot hq]

theorem quat_act_conj_left {q : RotQuat} (hq : q ≠ 0) (v : Vec) : quatAct (quatConj q) (quatAct q v) = v := by
  have h : quatConj (quatConj q) = q := by
    funext i
    fin_cases i <;> simp [quatConj]
  simpa only [h] using quat_act_conj (quat_conj_ne_zero hq) v

/-- A common rotation anchors a chosen tangent frame and preserves every clearance. -/
theorem exists_anchoring_rotation (f : TangentFrame) :
    ∃ q : RotQuat, q ≠ 0 ∧ quatAct q f.foot = refFoot ∧ quatAct q f.direction = refDir := by
  obtain ⟨q, hq, hp, hu⟩ := exists_quat_of_frame f
  refine ⟨quatConj q, quat_conj_ne_zero hq, ?_, ?_⟩
  · rw [← hp, ← quat_act_foot hq, quat_act_conj_left hq]
  · rw [← hu, ← quat_act_direction hq, quat_act_conj_left hq]

/-- The chord and cross constraints for two rotation quaternions with positive
denominators cleared. Equality is part of both comparisons. -/
theorem quat_polynomial_clearance {q r : RotQuat} (hq : q ≠ 0) (hr : r ≠ 0) (t : ℝ) :
    let f := frameOfQuat q hq
    let g := frameOfQuat r hr
    let A := quatSq r • quatFootNum q - quatSq q • quatFootNum r
    let V := quatDirNum q ⨯₃ quatDirNum r
    let W := quatSq q * quatSq r
    ClearanceSq f.foot f.direction g.foot g.direction t ↔
      t * W^2 ≤ sqNorm A ∧ t * W^2 * sqNorm V ≤ (A ⬝ᵥ V)^2 := by
  dsimp only
  let f := frameOfQuat q hq
  let g := frameOfQuat r hr
  let A := quatSq r • quatFootNum q - quatSq q • quatFootNum r
  let V := quatDirNum q ⨯₃ quatDirNum r
  let W := quatSq q * quatSq r
  change ClearanceSq f.foot f.direction g.foot g.direction t ↔
    t * W^2 ≤ sqNorm A ∧ t * W^2 * sqNorm V ≤ (A ⬝ᵥ V)^2
  have hq' := quat_sq_pos hq
  have hr' := quat_sq_pos hr
  have hW : 0 < W := mul_pos hq' hr'
  have hA : f.foot - g.foot = W⁻¹ • A := by
    funext i
    simp [f, g, A, W, frameOfQuat, Pi.sub_apply]
    field_simp [hq'.ne', hr'.ne']
  have hV : f.direction ⨯₃ g.direction = W⁻¹ • V := by
    simp [f, g, V, W, frameOfQuat, crossProduct, mul_inv_rev, mul_assoc]
  rw [clearanceSq_iff_polynomial f.direction_unit g.direction_unit f.perpendicular g.perpendicular]
  unfold PolynomialClearanceSq
  rw [hA, hV]
  simp only [sqNorm, smul_dotProduct, dotProduct_smul, smul_eq_mul]
  constructor
  · rintro ⟨hc, hb⟩
    constructor
    · calc
        t * W^2 ≤ W⁻¹ * (W⁻¹ * (A ⬝ᵥ A)) * W^2 :=
          mul_le_mul_of_nonneg_right hc (sq_nonneg W)
        _ = A ⬝ᵥ A := by field_simp
    · calc
        t * W^2 * (V ⬝ᵥ V) = t * (W⁻¹ * (W⁻¹ * (V ⬝ᵥ V))) * W^4 := by field_simp
        _ ≤ (W⁻¹ * (W⁻¹ * (A ⬝ᵥ V)))^2 * W^4 :=
          mul_le_mul_of_nonneg_right hb (by positivity)
        _ = (A ⬝ᵥ V)^2 := by field_simp
  · rintro ⟨hc, hb⟩
    constructor
    · calc
        t = (t * W^2) * (W⁻¹)^2 := by field_simp
        _ ≤ (A ⬝ᵥ A) * (W⁻¹)^2 := mul_le_mul_of_nonneg_right hc (sq_nonneg _)
        _ = W⁻¹ * (W⁻¹ * (A ⬝ᵥ A)) := by ring
    · calc
        t * (W⁻¹ * (W⁻¹ * (V ⬝ᵥ V))) = t * W^2 * (V ⬝ᵥ V) * (W⁻¹)^4 := by field_simp
        _ ≤ (A ⬝ᵥ V)^2 * (W⁻¹)^4 := mul_le_mul_of_nonneg_right hb (by positivity)
        _ = (W⁻¹ * (W⁻¹ * (A ⬝ᵥ V)))^2 := by ring

end CylinderInsertion
