module

public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.LinearAlgebra.CrossProduct
public import Mathlib.LinearAlgebra.Matrix.DotProduct
import Mathlib.Tactic

@[expose] public section

open scoped Matrix

namespace CylinderInsertion

abbrev Vec := Fin 3 → ℝ

def sqNorm (v : Vec) : ℝ := v ⬝ᵥ v

private theorem sqNorm_nonneg (v : Vec) : 0 ≤ sqNorm v := by
  rw [sqNorm, dotProduct]
  exact Finset.sum_nonneg (fun i _ => mul_self_nonneg (v i))

private theorem sqNorm_pos {v : Vec} (h : v ≠ 0) : 0 < sqNorm v := by
  apply lt_of_le_of_ne (sqNorm_nonneg v)
  intro h0
  exact h (dotProduct_self_eq_zero.mp h0.symm)

private theorem sqNorm_add_of_dot_zero {u v : Vec} (h : u ⬝ᵥ v = 0) :
    sqNorm (u + v) = sqNorm u + sqNorm v := by
  unfold sqNorm
  rw [add_dotProduct, dotProduct_add, dotProduct_add, h, dotProduct_comm v u, h]
  ring

private theorem sqNorm_cross (u v : Vec) :
    sqNorm (u ⨯₃ v) = sqNorm u * sqNorm v - (u ⬝ᵥ v)^2 := by
  unfold sqNorm
  rw [cross_dot_cross, dotProduct_comm v u]
  ring

/-- Every pair of affine points on the two lines has squared separation at least `q`. -/
def ClearanceSq (p u r v : Vec) (q : ℝ) : Prop :=
  ∀ s t : ℝ, q ≤ sqNorm (p - r + (s • u - t • v))

/-- The parallel and skew distance comparisons in polynomial form. -/
def PolynomialClearanceSq (p u r v : Vec) (q : ℝ) : Prop :=
  q ≤ sqNorm (p - r) ∧ q * sqNorm (u ⨯₃ v) ≤ ((p - r) ⬝ᵥ (u ⨯₃ v))^2

/-- For unit tangent frames the polynomial inequalities characterize line clearance. -/
theorem clearanceSq_iff_polynomial {p u r v : Vec} {q : ℝ}
    (hu : sqNorm u = 1) (hv : sqNorm v = 1)
    (hp : p ⬝ᵥ u = 0) (hr : r ⬝ᵥ v = 0) :
    ClearanceSq p u r v q ↔ PolynomialClearanceSq p u r v q := by
  let w := u ⨯₃ v
  let d := p - r
  have hwu : u ⬝ᵥ w = 0 := dot_self_cross u v
  have hwv : v ⬝ᵥ w = 0 := dot_cross_self u v
  have fixedDot (s t : ℝ) : (d + (s • u - t • v)) ⬝ᵥ w = d ⬝ᵥ w := by
    simp only [add_dotProduct, sub_dotProduct, smul_dotProduct, smul_eq_mul, hwu, hwv,
      mul_zero, sub_zero, add_zero]
  change (∀ s t : ℝ, q ≤ sqNorm (d + (s • u - t • v))) ↔
    q ≤ sqNorm d ∧ q * sqNorm w ≤ (d ⬝ᵥ w)^2
  by_cases hw : w = 0
  · have hu' : u ⬝ᵥ u = 1 := hu
    have hv' : v ⬝ᵥ v = 1 := hv
    have relU : u = (u ⬝ᵥ v) • v := by
      have rel := cross_cross_eq_smul_sub_smul u v v
      change w ⨯₃ v = _ at rel
      simpa [hw, hv', sub_eq_zero, eq_comm] using rel
    have relV : v = (v ⬝ᵥ u) • u := by
      have rel := cross_cross_eq_smul_sub_smul u v u
      change w ⨯₃ u = _ at rel
      simpa [hw, hu', sub_eq_zero, eq_comm] using rel
    have hdu : d ⬝ᵥ u = 0 := by
      rw [show d = p - r from rfl, sub_dotProduct, hp, show r ⬝ᵥ u = 0 by
        rw [relU, dotProduct_smul, hr]; simp]
      simp
    have hdv : d ⬝ᵥ v = 0 := by
      rw [show d = p - r from rfl, sub_dotProduct, hr, show p ⬝ᵥ v = 0 by
        rw [relV, dotProduct_smul, hp]; simp]
      simp
    constructor
    · intro h
      exact ⟨by simpa using h 0 0, by simp [hw, sqNorm]⟩
    · intro h s t
      have hor : d ⬝ᵥ (s • u - t • v) = 0 := by
        rw [dotProduct_sub, dotProduct_smul, dotProduct_smul, hdu, hdv]
        simp
      rw [sqNorm_add_of_dot_zero hor]
      exact le_add_of_le_of_nonneg h.1 (sqNorm_nonneg _)
  · have hwpos := sqNorm_pos hw
    constructor
    · intro h
      refine ⟨by simpa using h 0 0, ?_⟩
      let c := u ⬝ᵥ v
      let a := d ⬝ᵥ u
      let b := d ⬝ᵥ v
      let D := 1 - c^2
      have hD : sqNorm w = D := by
        change sqNorm (u ⨯₃ v) = 1 - (u ⬝ᵥ v)^2
        rw [sqNorm_cross, hu, hv, one_mul]
      have hDpos : 0 < D := hD ▸ hwpos
      let s := (c*b - a)/D
      let t := (b - c*a)/D
      let z := d + (s • u - t • v)
      have hzu : z ⬝ᵥ u = 0 := by
        change (d + (s • u - t • v)) ⬝ᵥ u = 0
        simp only [add_dotProduct, sub_dotProduct, smul_dotProduct, smul_eq_mul,
          show u ⬝ᵥ u = 1 from hu, dotProduct_comm v u]
        change a + (s * 1 - t * c) = 0
        dsimp only [s, t]
        field_simp [ne_of_gt hDpos]
        dsimp only [D]
        ring
      have hzv : z ⬝ᵥ v = 0 := by
        change (d + (s • u - t • v)) ⬝ᵥ v = 0
        simp only [add_dotProduct, sub_dotProduct, smul_dotProduct, smul_eq_mul,
          show v ⬝ᵥ v = 1 from hv]
        change b + (s * c - t * 1) = 0
        dsimp only [s, t]
        field_simp [ne_of_gt hDpos]
        dsimp only [D]
        ring
      have hzCross : z ⨯₃ w = 0 := by
        change z ⨯₃ (u ⨯₃ v) = 0
        rw [cross_cross_eq_smul_sub_smul', dotProduct_comm u z, hzu, hzv]
        simp
      have hEq : sqNorm z * sqNorm w = (d ⬝ᵥ w)^2 := by
        have he := sqNorm_cross z w
        rw [hzCross, show z ⬝ᵥ w = d ⬝ᵥ w from fixedDot s t] at he
        simp [sqNorm] at he
        unfold sqNorm
        linarith
      calc
        q * sqNorm w ≤ sqNorm z * sqNorm w := mul_le_mul_of_nonneg_right (h s t) hwpos.le
        _ = (d ⬝ᵥ w)^2 := hEq
    · intro h s t
      let z := d + (s • u - t • v)
      change q ≤ sqNorm z
      refine le_of_mul_le_mul_right (h.2.trans ?_) hwpos
      have he := sqNorm_cross z w
      rw [show z ⬝ᵥ w = d ⬝ᵥ w from fixedDot s t] at he
      linarith [sqNorm_nonneg (z ⨯₃ w)]

/-- A line through a unit foot in a perpendicular unit direction. -/
structure TangentFrame where
  foot : Vec
  direction : Vec
  foot_unit : sqNorm foot = 1
  direction_unit : sqNorm direction = 1
  perpendicular : foot ⬝ᵥ direction = 0

@[simp] theorem TangentFrame.sqNorm_at (f : TangentFrame) (t : ℝ) :
    sqNorm (f.foot + t • f.direction) = 1 + t^2 := by
  have h : f.foot ⬝ᵥ (t • f.direction) = 0 := by
    simp [dotProduct_smul, f.perpendicular]
  rw [sqNorm_add_of_dot_zero h, f.foot_unit]
  simp only [sqNorm, smul_dotProduct, dotProduct_smul, smul_eq_mul]
  rw [show f.direction ⬝ᵥ f.direction = 1 from f.direction_unit]
  ring

private theorem sqNorm_smul (c : ℝ) (v : Vec) : sqNorm (c • v) = c ^ 2 * sqNorm v := by
  simp only [sqNorm, smul_dotProduct, dotProduct_smul, smul_eq_mul]
  ring

private def twistDirection (f : TangentFrame) (t : ℝ) : Vec :=
  f.direction + t • (f.foot ⨯₃ f.direction)

private noncomputable def tangentTwist (f : TangentFrame) (t : ℝ) : TangentFrame where
  foot := f.foot
  direction := (Real.sqrt (1 + t ^ 2))⁻¹ • twistDirection f t
  foot_unit := f.foot_unit
  direction_unit := by
    have hpos : 0 < 1 + t ^ 2 := by positivity
    have hc := Real.sq_sqrt hpos.le
    have horth : f.direction ⬝ᵥ (t • (f.foot ⨯₃ f.direction)) = 0 := by
      simp [dotProduct_smul, dot_cross_self]
    rw [sqNorm_smul, twistDirection, sqNorm_add_of_dot_zero horth, f.direction_unit,
      sqNorm_smul, sqNorm_cross, f.foot_unit, f.direction_unit, f.perpendicular]
    simp [inv_pow, hc, hpos.ne']
  perpendicular := by
    simp [twistDirection, dotProduct_smul, dotProduct_add, f.perpendicular, dot_self_cross]

private def skewSlack (d : Vec) (q : ℝ) (w : Vec) : ℝ :=
  (d ⬝ᵥ w)^2 - q * sqNorm w

private theorem skewSlack_smul (d : Vec) (q c : ℝ) (w : Vec) :
    skewSlack d q (c • w) = c ^ 2 * skewSlack d q w := by
  simp only [skewSlack, dotProduct_smul, smul_eq_mul, sqNorm_smul]
  ring

private theorem skewSlack_continuous (d : Vec) (q : ℝ) : Continuous (skewSlack d q) := by
  unfold skewSlack sqNorm dotProduct
  fun_prop

open Filter Topology in
private theorem eventually_twist_slack (f g : TangentFrame) {low high : ℝ}
    (hlow : 0 ≤ low) (hgap : low < high)
    (h : PolynomialClearanceSq f.foot f.direction g.foot g.direction high) :
    ∀ᶠ t : ℝ in 𝓝[≠] (0 : ℝ),
      0 < skewSlack (f.foot - g.foot) low (twistDirection f t ⨯₃ twistDirection g t) := by
  let p := f.foot
  let r := g.foot
  let u := f.direction
  let v := g.direction
  let d := p - r
  let a := u ⨯₃ v
  let b := u ⨯₃ (r ⨯₃ v) + (p ⨯₃ u) ⨯₃ v
  let c := (p ⨯₃ u) ⨯₃ (r ⨯₃ v)
  have expand (t : ℝ) :
      twistDirection f t ⨯₃ twistDirection g t = a + t • (b + t • c) := by
    change (u + t • (p ⨯₃ u)) ⨯₃ (v + t • (r ⨯₃ v)) = _
    simp only [a, b, c, map_add, LinearMap.add_apply, map_smul, LinearMap.smul_apply, smul_add]
    abel
  have hbc : Continuous (fun t : ℝ => b + t • c) := by fun_prop
  simp_rw [expand]
  by_cases ha : a = 0
  · have hu : u ⬝ᵥ u = 1 := f.direction_unit
    have hv : v ⬝ᵥ v = 1 := g.direction_unit
    have huv : u = (u ⬝ᵥ v) • v := by
      have rel := cross_cross_eq_smul_sub_smul u v v
      change a ⨯₃ v = _ at rel
      simpa [ha, hv, sub_eq_zero, eq_comm] using rel
    have hvu : v = (v ⬝ᵥ u) • u := by
      have rel := cross_cross_eq_smul_sub_smul u v u
      change a ⨯₃ u = _ at rel
      simpa [ha, hu, sub_eq_zero, eq_comm] using rel
    have hru : r ⬝ᵥ u = 0 := by rw [huv, dotProduct_smul, g.perpendicular]; simp
    have hpv : p ⬝ᵥ v = 0 := by rw [hvu, dotProduct_smul, f.perpendicular]; simp
    have hb : b = (-(u ⬝ᵥ v)) • d := by
      simp [b, d, cross_cross_eq_smul_sub_smul, cross_cross_eq_smul_sub_smul',
        hru, hpv, smul_sub, add_comm]
    have hcoef : (u ⬝ᵥ v)^2 = 1 := by
      have he := sqNorm_cross u v
      change sqNorm a = _ at he
      rw [ha, f.direction_unit, g.direction_unit] at he
      simp only [sqNorm, zero_dotProduct, one_mul] at he
      linarith
    have hstart : 0 < skewSlack d low b := by
      have hchord : high ≤ sqNorm d := h.1
      have hdpos : 0 < sqNorm d := by linarith
      rw [hb, skewSlack_smul, neg_sq, hcoef, one_mul, skewSlack]
      change 0 < sqNorm d ^ 2 - low * sqNorm d
      calc
        0 < sqNorm d * (sqNorm d - low) :=
          mul_pos hdpos (sub_pos.mpr (hgap.trans_le hchord))
        _ = _ := by ring
    have hcont := (skewSlack_continuous d low).comp hbc
    have hnear : ∀ᶠ t : ℝ in 𝓝 (0 : ℝ), 0 < skewSlack d low (b + t • c) :=
      continuousAt_const.eventually_lt hcont.continuousAt (by simpa using hstart)
    filter_upwards [hnear.filter_mono nhdsWithin_le_nhds,
      self_mem_nhdsWithin (s := {0}ᶜ) (a := (0 : ℝ))] with t ht hne
    rw [ha, zero_add, skewSlack_smul]
    exact mul_pos (sq_pos_of_ne_zero (by simpa using hne)) ht
  · have hstart : 0 < skewSlack d low a := by
      rw [skewSlack, sub_pos]
      exact (mul_lt_mul_of_pos_right hgap (sqNorm_pos ha)).trans_le h.2
    have hcont : Continuous (fun t : ℝ => skewSlack d low (a + t • (b + t • c))) :=
      (skewSlack_continuous d low).comp (by fun_prop)
    exact (continuousAt_const.eventually_lt hcont.continuousAt
      (by simpa using hstart)).filter_mono nhdsWithin_le_nhds

open Filter Topology in
/-- At a strictly smaller nonnegative squared clearance, a finite tangent family can
keep its feet and have pairwise distinct unoriented directions. -/
theorem exists_distinct_directions_at_lower_clearance {n : ℕ} (frames : Fin n → TangentFrame)
    {low high : ℝ} (hlow : 0 ≤ low) (hgap : low < high)
    (h : ∀ i j, i < j → PolynomialClearanceSq (frames i).foot (frames i).direction
      (frames j).foot (frames j).direction high) :
    ∃ twisted : Fin n → TangentFrame, (∀ i, (twisted i).foot = (frames i).foot) ∧
      ∀ i j, i < j →
        (twisted i).direction ⨯₃ (twisted j).direction ≠ 0 ∧
        PolynomialClearanceSq (twisted i).foot (twisted i).direction
          (twisted j).foot (twisted j).direction low := by
  have hnear : ∀ᶠ t : ℝ in 𝓝[≠] (0 : ℝ), ∀ i j, i < j →
      0 < skewSlack ((frames i).foot - (frames j).foot) low
        (twistDirection (frames i) t ⨯₃ twistDirection (frames j) t) := by
    simp only [eventually_all]
    exact fun i j hij => eventually_twist_slack _ _ hlow hgap (h i j hij)
  obtain ⟨t, ht⟩ := hnear.exists
  refine ⟨fun i => tangentTwist (frames i) t, fun _ => rfl, fun i j hij => ?_⟩
  let z := (Real.sqrt (1 + t ^ 2))⁻¹
  have hz : z ≠ 0 := inv_ne_zero (Real.sqrt_pos.mpr (by positivity)).ne'
  let w := twistDirection (frames i) t ⨯₃ twistDirection (frames j) t
  let d := (frames i).foot - (frames j).foot
  have hcross : (tangentTwist (frames i) t).direction ⨯₃ (tangentTwist (frames j) t).direction =
      (z * z) • w := by
    change (z • twistDirection (frames i) t) ⨯₃ (z • twistDirection (frames j) t) = _
    simp only [map_smul, LinearMap.smul_apply, smul_smul, w]
  have hslack : 0 < skewSlack d low ((z * z) • w) := by
    rw [skewSlack_smul]
    exact mul_pos (sq_pos_of_ne_zero (mul_ne_zero hz hz)) (ht i j hij)
  have hne : (z * z) • w ≠ 0 := by
    intro he
    simp [he, skewSlack, sqNorm] at hslack
  refine ⟨hcross ▸ hne, (hgap.le.trans (h i j hij).1), ?_⟩
  rw [hcross]
  exact (sub_pos.mp hslack).le

/-- Distinct open radius-`ρ` tubes have disjoint interiors when no point lies within
radius `ρ` of a point on each axis. -/
def TubeInteriorsDisjoint (p u r v : Vec) (ρ : ℝ) : Prop :=
  ∀ x : Vec, ∀ s t : ℝ,
    ¬ (sqNorm (x - (p + s • u)) < ρ^2 ∧ sqNorm (x - (r + t • v)) < ρ^2)

private theorem sqNorm_midpoint_left (a b : Vec) :
    sqNorm ((1 / 2 : ℝ) • (a + b) - a) = sqNorm (a - b) / 4 := by
  simp only [sqNorm, dotProduct, Fin.sum_univ_three, Pi.sub_apply, Pi.add_apply,
    Pi.smul_apply, smul_eq_mul]
  ring

private theorem sqNorm_midpoint_right (a b : Vec) :
    sqNorm ((1 / 2 : ℝ) • (a + b) - b) = sqNorm (a - b) / 4 := by
  simp only [sqNorm, dotProduct, Fin.sum_univ_three, Pi.sub_apply, Pi.add_apply,
    Pi.smul_apply, smul_eq_mul]
  ring

private theorem sqNorm_sub_le_of_point (x a b : Vec) :
    sqNorm (a - b) ≤ 2 * (sqNorm (x - a) + sqNorm (x - b)) := by
  calc
    sqNorm (a - b) ≤ sqNorm (a - b) + sqNorm ((x - a) + (x - b)) :=
      le_add_of_nonneg_right (sqNorm_nonneg _)
    _ = 2 * (sqNorm (x - a) + sqNorm (x - b)) := by
      simp only [sqNorm, dotProduct, Fin.sum_univ_three, Pi.sub_apply, Pi.add_apply]
      ring

/-- Tubes of equal radius have disjoint interiors exactly at axis clearance at least
 the diameter. The affine quantifiers include parallel and intersecting axes. -/
theorem tubeInteriorsDisjoint_iff_clearanceSq (p u r v : Vec) (ρ : ℝ) :
    TubeInteriorsDisjoint p u r v ρ ↔ ClearanceSq p u r v ((2 * ρ)^2) := by
  have gap (s t : ℝ) : p - r + (s • u - t • v) = (p + s • u) - (r + t • v) := by
    abel
  constructor
  · intro h s t
    rw [gap]
    by_contra! hs
    apply h ((1 / 2 : ℝ) • ((p + s • u) + (r + t • v))) s t
    rw [sqNorm_midpoint_left, sqNorm_midpoint_right]
    constructor <;> nlinarith
  · intro h x s t ⟨ha, hb⟩
    have hd := h s t
    rw [gap] at hd
    nlinarith [sqNorm_sub_le_of_point x (p + s • u) (r + t • v)]

/-- The perpendicular foot of the axis through `a` in the unit direction `u`. -/
def axisFoot (a u : Vec) : Vec := a - (a ⬝ᵥ u) • u

theorem axisFoot_perpendicular (a u : Vec) (hu : sqNorm u = 1) :
    axisFoot a u ⬝ᵥ u = 0 := by
  simp [axisFoot, sub_dotProduct, smul_dotProduct, show u ⬝ᵥ u = 1 from hu]

theorem point_on_axis (a u : Vec) (t : ℝ) :
    a + t • u = axisFoot a u + (t + a ⬝ᵥ u) • u := by
  simp only [axisFoot, add_smul]
  abel

theorem sqNorm_axis_point (a u : Vec) (hu : sqNorm u = 1) (t : ℝ) :
    sqNorm (a + t • u) = sqNorm (axisFoot a u) + (t + a ⬝ᵥ u)^2 := by
  rw [point_on_axis, sqNorm_add_of_dot_zero, sqNorm_smul, hu, mul_one]
  simp [dotProduct_smul, axisFoot_perpendicular a u hu]

/-- The axis touches a sphere without entering its interior exactly when the foot is
on that sphere. -/
theorem axis_tangent_iff (a u : Vec) (hu : sqNorm u = 1) (radius : ℝ) :
    ((∃ t : ℝ, sqNorm (a + t • u) = radius^2) ∧
      (∀ t : ℝ, radius^2 ≤ sqNorm (a + t • u))) ↔ sqNorm (axisFoot a u) = radius^2 := by
  constructor
  · rintro ⟨⟨t, ht⟩, h⟩
    have hmin := h (-(a ⬝ᵥ u))
    rw [sqNorm_axis_point a u hu] at ht hmin
    simp at hmin
    linarith [sq_nonneg (t + a ⬝ᵥ u)]
  · intro h
    refine ⟨⟨-(a ⬝ᵥ u), ?_⟩, ?_⟩
    · rw [sqNorm_axis_point a u hu, h]
      ring
    intro t
    rw [sqNorm_axis_point a u hu, h]
    exact le_add_of_nonneg_right (sq_nonneg _)

/-- Dividing the physical foot by the radius of its tangency sphere gives a
normalized tangent frame. -/
theorem exists_normalized_frame (a u : Vec) (hu : sqNorm u = 1) {ρ : ℝ} (hρ : 0 ≤ ρ)
    (h : sqNorm (axisFoot a u) = (1 + ρ)^2) :
    ∃ f : TangentFrame, (1 + ρ) • f.foot = axisFoot a u ∧ f.direction = u := by
  have hn : 1 + ρ ≠ 0 := by positivity
  refine ⟨⟨(1 + ρ)⁻¹ • axisFoot a u, u, ?_, hu, ?_⟩, ?_, rfl⟩
  · rw [sqNorm_smul, h]
    field_simp
  · simp [smul_dotProduct, axisFoot_perpendicular a u hu]
  · rw [smul_smul, mul_inv_cancel₀ hn, one_smul]

/-- Scaling the feet of two axes scales the squared clearance by the square of
 the homothety factor. -/
theorem clearanceSq_scale (p u r v : Vec) (q a : ℝ) (ha : a ≠ 0) :
    ClearanceSq (a • p) u (a • r) v (a^2 * q) ↔ ClearanceSq p u r v q := by
  have pos : 0 < a^2 := sq_pos_of_ne_zero ha
  have scaled (s t : ℝ) :
      a • p - a • r + ((a * s) • u - (a * t) • v) =
      a • (p - r + (s • u - t • v)) := by
    simp only [smul_add, smul_sub, smul_smul]
  constructor
  · intro h s t
    have hs := h (a * s) (a * t)
    rw [scaled, sqNorm_smul] at hs
    exact le_of_mul_le_mul_left hs pos
  · intro h s t
    have hs := mul_le_mul_of_nonneg_left (h (s / a) (t / a)) pos.le
    rw [← sqNorm_smul, ← scaled] at hs
    simpa [show a * (s / a) = s by field_simp, show a * (t / a) = t by field_simp] using hs

/-- At common cylinder radius `ρ`, normalized tangent axes are separated by
 `2 * ρ / (1 + ρ)` exactly when the cylinder interiors are disjoint. -/
theorem normalized_tubes_iff (f g : TangentFrame) (ρ : ℝ) (hρ : 0 ≤ ρ) :
    TubeInteriorsDisjoint ((1 + ρ) • f.foot) f.direction ((1 + ρ) • g.foot) g.direction ρ ↔
    PolynomialClearanceSq f.foot f.direction g.foot g.direction ((2 * ρ / (1 + ρ))^2) := by
  have hn : 1 + ρ ≠ 0 := by positivity
  rw [tubeInteriorsDisjoint_iff_clearanceSq,
    show (2 * ρ)^2 = (1 + ρ)^2 * (2 * ρ / (1 + ρ))^2 by field_simp,
    clearanceSq_scale _ _ _ _ _ _ hn,
    clearanceSq_iff_polynomial f.direction_unit g.direction_unit f.perpendicular g.perpendicular]

/-- Reversing one unit direction preserves the set of squared clearances. -/
theorem clearanceSq_neg_left (p u r v : Vec) (q : ℝ) :
    ClearanceSq p (-u) r v q ↔ ClearanceSq p u r v q := by
  constructor <;> intro h s t <;> simpa [smul_neg, neg_smul] using h (-s) t

/-- Unit-length directions eliminate the cross product from its squared norm. -/
theorem polynomialClearanceSq_iff_unit_gram (p u r v : Vec) (q : ℝ)
    (hu : sqNorm u = 1) (hv : sqNorm v = 1) :
    PolynomialClearanceSq p u r v q ↔
      q ≤ sqNorm (p - r) ∧ q * (1 - (u ⬝ᵥ v)^2) ≤ ((p - r) ⬝ᵥ (u ⨯₃ v))^2 := by
  unfold PolynomialClearanceSq
  rw [sqNorm_cross, hu, hv, one_mul]

/-- The radius of the regular octagonal ring around the unit ball. -/
noncomputable def octagonRadius : ℝ :=
  Real.sin (Real.pi / 8) / (1 - Real.sin (Real.pi / 8))

private theorem octagon_sine_bounds : 0 ≤ Real.sin (Real.pi / 8) ∧ Real.sin (Real.pi / 8) < 1 := by
  have h2 : (Real.sqrt 2)^2 = 2 := Real.sq_sqrt (by norm_num)
  have h2n := Real.sqrt_nonneg 2
  have h2le : Real.sqrt 2 ≤ 2 := by nlinarith
  have hs : (Real.sqrt (2 - Real.sqrt 2))^2 = 2 - Real.sqrt 2 :=
    Real.sq_sqrt (sub_nonneg.mpr h2le)
  rw [Real.sin_pi_div_eight]
  have hsn := Real.sqrt_nonneg (2 - Real.sqrt 2)
  constructor <;> nlinarith

theorem octagonRadius_nonneg : 0 ≤ octagonRadius :=
  div_nonneg octagon_sine_bounds.1 (sub_pos.mpr octagon_sine_bounds.2).le

/-- The cylinder-to-axis scaling at the octagonal radius gives its unit foot chord. -/
theorem normalized_octagon_radius :
    2 * octagonRadius / (1 + octagonRadius) = Real.sqrt (2 - Real.sqrt 2) := by
  let s := Real.sin (Real.pi / 8)
  have h : 1 - s ≠ 0 := ne_of_gt (sub_pos.mpr octagon_sine_bounds.2)
  change 2 * (s / (1 - s)) / (1 + s / (1 - s)) = _
  have hs : 1 + s / (1 - s) = 1 / (1 - s) := by
    field_simp
    ring
  rw [hs]
  calc
    _ = 2 * s := by field_simp
    _ = Real.sqrt (2 - Real.sqrt 2) := by dsimp [s]; rw [Real.sin_pi_div_eight]; ring

/-- At the octagonal radius, cylinder nonoverlap is equivalent to the target
polynomial inequalities with threshold `2 - √2`. -/
theorem octagon_tubes_iff (f g : TangentFrame) :
    TubeInteriorsDisjoint ((1 + octagonRadius) • f.foot) f.direction
      ((1 + octagonRadius) • g.foot) g.direction octagonRadius ↔
    PolynomialClearanceSq f.foot f.direction g.foot g.direction (2 - Real.sqrt 2) := by
  have hr : (Real.sqrt 2)^2 = 2 := Real.sq_sqrt (by norm_num)
  have h : 0 ≤ 2 - Real.sqrt 2 := by nlinarith [Real.sqrt_nonneg 2]
  rw [normalized_tubes_iff f g _ octagonRadius_nonneg, normalized_octagon_radius, Real.sq_sqrt h]

/-- The pairwise polynomial system is equivalent to nonoverlap for the entire family. -/
theorem octagon_family_iff {n : ℕ} (frames : Fin n → TangentFrame) :
    (∀ i j, i < j →
      TubeInteriorsDisjoint ((1 + octagonRadius) • (frames i).foot) (frames i).direction
        ((1 + octagonRadius) • (frames j).foot) (frames j).direction octagonRadius) ↔
    (∀ i j, i < j → PolynomialClearanceSq (frames i).foot (frames i).direction
      (frames j).foot (frames j).direction (2 - Real.sqrt 2)) := by
  constructor
  · intro h i j hij
    exact (octagon_tubes_iff (frames i) (frames j)).mp (h i j hij)
  · intro h i j hij
    exact (octagon_tubes_iff (frames i) (frames j)).mpr (h i j hij)

/-- An insertion at the octagonal radius implies a nine-axis family at clearance
`153 / 200` with pairwise distinct unoriented directions. -/
theorem octagon_insertion_implies_distinct_directions (frames : Fin 9 → TangentFrame)
    (h : ∀ i j, i < j →
      TubeInteriorsDisjoint ((1 + octagonRadius) • (frames i).foot) (frames i).direction
        ((1 + octagonRadius) • (frames j).foot) (frames j).direction octagonRadius) :
    ∃ twisted : Fin 9 → TangentFrame, (∀ i, (twisted i).foot = (frames i).foot) ∧
      ∀ i j, i < j →
        (twisted i).direction ⨯₃ (twisted j).direction ≠ 0 ∧
        PolynomialClearanceSq (twisted i).foot (twisted i).direction
          (twisted j).foot (twisted j).direction ((153 / 200 : ℝ) ^ 2) := by
  apply exists_distinct_directions_at_lower_clearance frames (by positivity) _
    ((octagon_family_iff frames).mp h)
  suffices Real.sqrt 2 < 2 - (153 / 200 : ℝ) ^ 2 by linarith
  exact (sq_lt_sq₀ (Real.sqrt_nonneg 2) (by norm_num)).mp
    (by rw [Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]; norm_num)

end CylinderInsertion
