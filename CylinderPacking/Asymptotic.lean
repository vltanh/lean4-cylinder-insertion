module

public import CylinderPacking.Defs
public import CylinderPacking.CubeDigits

/-!
The angular separation estimate and the one-scale cylinder packing.
-/

@[expose] public noncomputable section

open Filter
namespace CylinderPacking.Asymptotic
open CylinderPacking.CubeDigits

theorem truncate {n m : ℕ} {d : ℝ} (hm : m ≤ n) (h : HasClearance n d) :
    HasClearance m d := by
  obtain ⟨a, ht, hs⟩ := h
  exact ⟨fun i => a (Fin.castLE hm i), fun i => ht _, fun i j hij =>
    hs _ _ (fun eq => hij (Fin.ext (congrArg (fun i : Fin n => i.val) eq)))⟩

theorem weaken {n : ℕ} {d e : ℝ} (he : 0 ≤ e) (hed : e ≤ d)
    (h : HasClearance n d) : HasClearance n e := by
  obtain ⟨a, ht, hs⟩ := h
  refine ⟨a, ht, fun i j hij t u => le_trans ?_ (hs i j hij t u)⟩
  nlinarith [mul_nonneg (sub_nonneg.mpr hed) (show 0 ≤ d + e by linarith)]

theorem dot_self_nonneg (v : V) : 0 ≤ dot v v := by
  unfold dot
  nlinarith [sq_nonneg v.1, sq_nonneg v.2.1, sq_nonneg v.2.2]

/-- Interpret the coordinate triple in Euclidean space. -/
def toEuclidean (p : V) : EuclideanSpace ℝ (Fin 3) :=
  WithLp.toLp 2 ![p.1, p.2.1, p.2.2]

/-- The coordinate dot product gives the squared Euclidean distance. -/
theorem dist_sq_toEuclidean (p q : V) :
    dist (toEuclidean p) (toEuclidean q) ^ 2 = dot (p - q) (p - q) := by
  rw [PiLp.dist_sq_eq_of_L2, Fin.sum_univ_three]
  simp [toEuclidean, Real.dist_eq, dot, pow_two]

/-- For nonnegative clearance the normalized condition uses ordinary Euclidean distance. -/
theorem separated_iff_dist (a b : Axis) {d : ℝ} (hd : 0 ≤ d) :
    Separated a b d ↔ ∀ t u : ℝ,
      d ≤ dist (toEuclidean (atParam a t)) (toEuclidean (atParam b u)) := by
  simp only [Separated, ← dist_sq_toEuclidean, sq_le_sq₀ hd dist_nonneg]

/-- Three unit feet cannot all have squared chord length greater than 3. -/
private theorem three_feet (a b c : V)
    (ha : dot a a = 1) (hb : dot b b = 1) (hc : dot c c = 1) :
    dot (a - b) (a - b) ≤ 3 ∨ dot (b - c) (b - c) ≤ 3 ∨ dot (c - a) (c - a) ≤ 3 := by
  by_contra! h
  obtain ⟨hab, hbc, hca⟩ := h
  have hp := dot_self_nonneg (a + b + c)
  simp [dot] at *
  nlinarith

theorem radii_bounded (n : ℕ) (hn : 3 ≤ n) : BddAbove (Radii n) := by
  refine ⟨8, ?_⟩
  rintro r ⟨hr, axes⟩
  by_contra! h
  have ⟨a, ht, hs⟩ := truncate hn axes
  let d := 2 * r / (1 + r)
  have hd : (16 : ℝ) / 9 < d := by
    dsimp [d]
    apply (lt_div_iff₀ (by positivity : 0 < 1 + r)).2
    linarith
  have hh (i j : Fin 3) (hij : i ≠ j) :
      d ^ 2 ≤ dot ((a i).foot - (a j).foot) ((a i).foot - (a j).foot) := by
    simpa [atParam, d] using hs i j hij 0 0
  have h01 := hh 0 1 (by decide)
  have h12 := hh 1 2 (by decide)
  have h20 := hh 2 0 (by decide)
  rcases three_feet _ _ _ (ht 0).1 (ht 1).1 (ht 2).1 with h'|h'|h' <;>
    nlinarith [sq_nonneg (d - 16 / 9)]

theorem radius_ge_half_clearance {n : ℕ} (hn : 3 ≤ n) {d : ℝ}
    (hd : 0 ≤ d) (ha : HasClearance n d) : d / 2 ≤ R n := by
  apply le_csSup (radii_bounded n hn)
  refine ⟨by positivity, weaken (by positivity) ?_ ha⟩
  apply (div_le_iff₀ (by positivity : 0 < 1 + d / 2)).2
  nlinarith [sq_nonneg d]

def c : ℝ := Real.sqrt (2 / 3 : ℝ)
def s : ℝ := Real.sqrt (1 / 3 : ℝ)
def b : ℝ := c * (1 - c ^ 2) / 12

def flag (x τ : ℝ) : Axis :=
  ⟨(-c * Real.cos x * Real.cos τ - Real.sin x * Real.sin τ,
    -c * Real.sin x * Real.cos τ + Real.cos x * Real.sin τ, s * Real.cos τ),
   (s * Real.cos x, s * Real.sin x, c)⟩

theorem cs : c ^ 2 = 2 / 3 ∧ s ^ 2 = 1 / 3 := by
  constructor <;> exact Real.sq_sqrt (by norm_num)

theorem b_pos : 0 < b := by
  unfold b
  rw [cs.1]
  have hc : 0 < c := Real.sqrt_pos.2 (by norm_num)
  positivity

theorem flag_tangent (x τ : ℝ) : Tangent (flag x τ) := by
  have u := Real.sin_sq_add_cos_sq x
  have v := Real.sin_sq_add_cos_sq τ
  have w : c ^ 2 + s ^ 2 = 1 := by rw [cs.1, cs.2]; norm_num
  unfold Tangent flag dot
  dsimp
  constructor
  · linear_combination (c ^ 2 * Real.cos τ ^ 2 + Real.sin τ ^ 2) * u +
      Real.cos τ ^ 2 * w + v
  constructor
  · linear_combination s ^ 2 * u + w
  · linear_combination -c * s * Real.cos τ * u

def phase (h : ℝ) : ℝ := 2 * Real.arctan (c * Real.tan (h / 2))

/-- Mean value on the symmetric interval of radius |h|. -/
private theorem primitive_order {F G : ℝ → ℝ} (m : ℕ) (h0 : F 0 = 0)
    (hd : ∀ x, |x| ≤ 1 / 4 → HasDerivAt F (G x) x)
    (hb : ∀ x, |x| ≤ 1 / 4 → |G x| ≤ |x| ^ m)
    (h : ℝ) (hh : |h| ≤ 1 / 4) : |F h| ≤ |h| ^ (m + 1) := by
  let I := Set.Icc (-|h|) |h|
  have hx {x : ℝ} (hmem : x ∈ I) : |x| ≤ |h| := abs_le.mpr hmem
  have hn : ∀ x ∈ I, HasDerivWithinAt F (G x) I x :=
    fun x hmem => (hd x ((hx hmem).trans hh)).hasDerivWithinAt
  have hbound : ∀ x ∈ I, ‖G x‖ ≤ |h| ^ m := by
    intro x hmem
    rw [Real.norm_eq_abs]
    exact (hb _ ((hx hmem).trans hh)).trans (pow_le_pow_left₀ (abs_nonneg _) (hx hmem) _)
  have hzero : (0 : ℝ) ∈ I := ⟨by linarith [abs_nonneg h], abs_nonneg h⟩
  have hlast : h ∈ I := abs_le.mp (le_refl |h|)
  have hmv := (convex_Icc (-|h|) |h|).norm_image_sub_le_of_norm_hasDerivWithin_le
    hn hbound hzero hlast
  simpa [Real.norm_eq_abs, h0, pow_succ] using hmv

/-- Two applications of the mean value inequality to the fourth-order
cosine estimate. A unit constant suffices for the phase estimate. -/
private theorem cos_six_local (x : ℝ) (hx : |x| ≤ 1 / 4) :
    |Real.cos x - 1 + x ^ 2 / 2 - x ^ 4 / 24| ≤ |x| ^ 6 := by
  have h₄ (y : ℝ) (hy : |y| ≤ 1 / 4) :
      |Real.cos y - 1 + y ^ 2 / 2| ≤ |y| ^ 4 := by
    rw [show Real.cos y - 1 + y ^ 2 / 2 = Real.cos y - (1 - y ^ 2 / 2) by ring]
    have h := Real.cos_bound (show |y| ≤ 1 by linarith)
    have hpow : 0 ≤ |y| ^ 4 := by positivity
    linarith
  have h₅ (y : ℝ) (hy : |y| ≤ 1 / 4) :
      |Real.sin y - y + y ^ 3 / 6| ≤ |y| ^ 5 := by
    apply primitive_order (F := fun t => Real.sin t - t + t ^ 3 / 6)
      (G := fun t => Real.cos t - 1 + t ^ 2 / 2) 4 (by simp) _ h₄ y hy
    intro t _
    convert ((Real.hasDerivAt_sin t).sub (hasDerivAt_id t)).add
      (((hasDerivAt_id t).pow 3).div_const 6) using 1 <;> first | (funext z; simp) | (norm_num; ring)
  apply primitive_order (F := fun t => Real.cos t - 1 + t ^ 2 / 2 - t ^ 4 / 24)
    (G := fun t => -(Real.sin t - t + t ^ 3 / 6)) 5 (by simp) _ _ x hx
  · intro t _
    convert (((Real.hasDerivAt_cos t).sub_const 1).add
      (((hasDerivAt_id t).pow 2).div_const 2)).sub
      (((hasDerivAt_id t).pow 4).div_const 24) using 1 <;> first | (funext z; simp) | (norm_num; ring)
  · intro t h
    rw [abs_neg]
    exact h₅ t h

theorem phase_hasDeriv_local (x : ℝ) (hx : |x| ≤ 1 / 4) :
    HasDerivAt phase (6 * c / (5 + Real.cos x)) x := by
  have hw : Real.cos (x / 2) ≠ 0 := (Real.cos_pos_of_le_one (by
    rw [abs_div]; norm_num; linarith)).ne'
  have hd : 5 + Real.cos x ≠ 0 := by linarith [Real.neg_one_le_cos x]
  have hdouble : Real.cos x = 2 * Real.cos (x / 2) ^ 2 - 1 := by
    calc Real.cos x = Real.cos (2 * (x / 2)) := by congr 1; ring
         _ = _ := Real.cos_two_mul _
  have hsum : Real.cos (x / 2) ^ 2 + c ^ 2 * Real.sin (x / 2) ^ 2 = (5 + Real.cos x) / 6 := by
    rw [hdouble, cs.1]
    nlinarith [Real.sin_sq_add_cos_sq (x / 2)]
  have hden : 1 + (c * (Real.sin (x / 2) / Real.cos (x / 2))) ^ 2 =
      ((5 + Real.cos x) / 6) / Real.cos (x / 2) ^ 2 := by
    rw [← hsum]
    field_simp [hw]
  have hhalf := (hasDerivAt_id x).div_const (2 : ℝ)
  have htan := (Real.hasDerivAt_tan hw).comp x hhalf
  have hcalc := (((htan.const_mul c).arctan).const_mul 2)
  convert hcalc using 1 <;> first | rfl | (dsimp; rw [Real.tan_eq_sin_div_cos, hden]; field_simp [hd, hw])

/-- The tuned inclination cancels the quartic term of the phase derivative. -/
theorem phase_remainder :
    ∃ K : ℝ, 0 < K ∧ ∀ h : ℝ, |h| ≤ 1 / 4 →
      |phase h - c * h - b * h ^ 3| ≤ K * |h| ^ 7 := by
  refine ⟨1, by norm_num, ?_⟩
  have hb : b = c / 36 := by unfold b; rw [cs.1]; ring
  have hc : 0 ≤ c := Real.sqrt_nonneg _
  have hc' : c ≤ 1 := by nlinarith [cs.1]
  intro h hh
  rw [one_mul]
  apply primitive_order (F := fun t => phase t - c * t - b * t ^ 3)
    (G := fun t => 6 * c / (5 + Real.cos t) - c - 3 * b * t ^ 2)
    6 (by simp [phase]) _ _ h hh
  · intro x hx
    convert ((phase_hasDeriv_local x hx).sub ((hasDerivAt_id x).const_mul c)).sub
      (((hasDerivAt_id x).pow 3).const_mul b) using 1 <;> first | (funext z; simp) | (norm_num; ring)
  · intro x hx
    let E := Real.cos x - 1 + x ^ 2 / 2 - x ^ 4 / 24
    have hE : |E| ≤ |x| ^ 6 := cos_six_local x hx
    have hden : 4 ≤ 5 + Real.cos x := by linarith [Real.neg_one_le_cos x]
    have hd : 0 < 5 + Real.cos x := by linarith
    have hquot : |c / (5 + Real.cos x)| ≤ 1 / 4 := by
      rw [abs_of_nonneg (div_nonneg hc hd.le)]
      apply (div_le_iff₀ hd).2
      linarith
    have hsq : x ^ 2 ≤ 1 := by
      have ht := pow_le_pow_left₀ (abs_nonneg _) (show |x| ≤ 1 by linarith) 2
      simpa [sq_abs] using ht
    have hg : |1 + x ^ 2 / 12| ≤ 2 := by
      rw [abs_of_nonneg (by positivity)]
      linarith
    have hid : 6 * c / (5 + Real.cos x) - c - 3 * b * x ^ 2 =
        -(c / (5 + Real.cos x)) * (x ^ 6 / 288 + (1 + x ^ 2 / 12) * E) := by
      dsimp [E]
      rw [hb]
      field_simp [hd.ne']; ring
    have hsum : |x ^ 6 / 288 + (1 + x ^ 2 / 12) * E| ≤ 3 * |x| ^ 6 := by
      calc _ ≤ |x ^ 6 / 288| + |(1 + x ^ 2 / 12) * E| := abs_add_le _ _
           _ = |x| ^ 6 / 288 + |1 + x ^ 2 / 12| * |E| := by simp [abs_div, abs_pow, abs_mul]
           _ ≤ |x| ^ 6 / 288 + 2 * |x| ^ 6 := by gcongr
           _ ≤ _ := by linarith [show 0 ≤ |x| ^ 6 by positivity]
    rw [hid, abs_mul, abs_neg]
    calc _ ≤ (1 / 4) * (3 * |x| ^ 6) := mul_le_mul hquot hsum (abs_nonneg _) (by norm_num)
         _ ≤ |x| ^ 6 := by linarith [show 0 ≤ |x| ^ 6 by positivity]

private def midNormal (m H : ℝ) : V :=
  (-c * Real.cos m, -c * Real.sin m, s * Real.cos H)

private theorem normal_axis_projection (m H τ t : ℝ) :
    dot (midNormal m H) (atParam (flag (m + H) τ) t) =
      Real.cos H * Real.cos τ + c * Real.sin H * Real.sin τ := by
  have h1 : Real.cos m * Real.cos (m + H) + Real.sin m * Real.sin (m + H) =
      Real.cos H := by
    rw [Real.cos_add, Real.sin_add]
    linear_combination Real.cos H * Real.sin_sq_add_cos_sq m
  have h2 : Real.cos m * Real.sin (m + H) - Real.sin m * Real.cos (m + H) =
      Real.sin H := by
    rw [Real.cos_add, Real.sin_add]
    linear_combination Real.sin H * Real.sin_sq_add_cos_sq m
  have hcs : c ^ 2 + s ^ 2 = 1 := by rw [cs.1, cs.2]; norm_num
  calc
    _ = (c ^ 2 * (Real.cos m * Real.cos (m + H) + Real.sin m * Real.sin (m + H)) +
          s ^ 2 * Real.cos H) * Real.cos τ +
        c * (Real.cos m * Real.sin (m + H) - Real.sin m * Real.cos (m + H)) *
          Real.sin τ +
        t * (-(c * s) * (Real.cos m * Real.cos (m + H) + Real.sin m * Real.sin (m + H)) +
          c * s * Real.cos H) := by
            dsimp [dot, midNormal, atParam, flag]
            ring
    _ = _ := by rw [h1, h2]; linear_combination Real.cos H * Real.cos τ * hcs

private theorem normal_sq_le_one (m H : ℝ) :
    dot (midNormal m H) (midNormal m H) ≤ 1 := by
  have hcos : Real.cos H ^ 2 ≤ 1 := by
    nlinarith [Real.sin_sq_add_cos_sq H, sq_nonneg (Real.sin H)]
  calc
    _ = c ^ 2 + s ^ 2 * Real.cos H ^ 2 := by
      dsimp [dot, midNormal]
      linear_combination c ^ 2 * Real.sin_sq_add_cos_sq m
    _ ≤ c ^ 2 + s ^ 2 * 1 :=
      add_le_add_right (mul_le_mul_of_nonneg_left hcos (sq_nonneg s)) _
    _ = 1 := by rw [cs.1, cs.2]; norm_num

private theorem projection_sq_le (w z : V) (hw : dot w w ≤ 1) :
    (dot w z) ^ 2 ≤ dot z z := by
  calc
    _ ≤ dot w w * dot z z := by
      unfold dot
      nlinarith [sq_nonneg (w.1 * z.2.1 - w.2.1 * z.1), sq_nonneg (w.1 * z.2.2 - w.2.2 * z.1),
        sq_nonneg (w.2.1 * z.2.2 - w.2.2 * z.2.1)]
    _ ≤ 1 * dot z z := mul_le_mul_of_nonneg_right hw (dot_self_nonneg z)
    _ = _ := one_mul _

private theorem cos_quarter_bound {x : ℝ} (hx : |x| ≤ 1 / 4) :
    3 / 4 ≤ Real.cos x := by
  obtain ⟨hl, hu⟩ := abs_le.mp hx
  nlinarith [Real.one_sub_sq_div_two_le_cos (x := x),
    mul_nonneg (show 0 ≤ x + 1 / 4 by linarith) (show 0 ≤ 1 / 4 - x by linarith)]

/-- A common normal gives a projection bound for arbitrary points on both axes,
including equal longitudes, for which the two directions are parallel. -/
theorem flag_projection (x y τ σ : ℝ)
    (hh : |x - y| ≤ 1 / 4) (hτ : |τ - Real.pi / 2| ≤ 1 / 4)
    (hσ : |σ - Real.pi / 2| ≤ 1 / 4) :
    Separated (flag x τ) (flag y σ) (|(τ - σ) - phase (x - y)| / 4) := by
  let m := (x + y) / 2
  let H := (x - y) / 2
  let θ := Real.arctan (c * Real.tan H)
  let M := (τ + σ) / 2
  let δ := (τ - σ) / 2 - θ
  let D := Real.cos H / Real.cos θ
  have hH : |H| ≤ 1 / 8 := by dsimp [H]; rw [abs_div]; norm_num; linarith
  have hcos := cos_quarter_bound (x := H) (by linarith)
  have hcos' : 0 < Real.cos H := by linarith
  have hc₀ : 0 ≤ c := Real.sqrt_nonneg _
  have hc₁ : c ≤ 1 := by nlinarith [cs.1]
  have htan : |Real.tan H| ≤ 1 / 4 := by
    rw [Real.tan_eq_sin_div_cos, abs_div, abs_of_pos hcos']
    apply (div_le_iff₀ hcos').2
    linarith [Real.abs_sin_le_abs (x := H)]
  have hθ : |θ| ≤ 1 / 4 := by
    calc
      _ ≤ |c * Real.tan H| := Real.abs_arctan_le_abs
      _ = c * |Real.tan H| := by rw [abs_mul, abs_of_nonneg hc₀]
      _ ≤ 1 * |Real.tan H| := mul_le_mul_of_nonneg_right hc₁ (abs_nonneg _)
      _ ≤ _ := by simpa using htan
  have hθcos : 0 < Real.cos θ := Real.cos_arctan_pos _
  have hD : 3 / 4 ≤ D := by
    apply (le_div_iff₀ hθcos).2
    linarith [Real.cos_le_one θ]
  have hdc : D * Real.cos θ = Real.cos H := div_mul_cancel₀ _ hθcos.ne'
  have hds : D * Real.sin θ = c * Real.sin H := by
    have he : Real.tan θ = c * Real.tan H := Real.tan_arctan _
    rw [Real.tan_eq_sin_div_cos, Real.tan_eq_sin_div_cos] at he
    field_simp [hθcos.ne', hcos'.ne'] at he
    dsimp [D]
    field_simp [hθcos.ne']
    nlinarith only [he]
  obtain ⟨hτl, hτu⟩ := abs_le.mp hτ
  obtain ⟨hσl, hσu⟩ := abs_le.mp hσ
  obtain ⟨hθl, hθu⟩ := abs_le.mp hθ
  have hM : 3 / 4 ≤ Real.sin M := by
    rw [← Real.cos_sub_pi_div_two]
    apply cos_quarter_bound
    dsimp [M]
    exact abs_le.mpr ⟨by linarith, by linarith⟩
  have hδ : |δ| ≤ Real.pi / 2 := by
    dsimp [δ]
    exact abs_le.mpr ⟨by linarith [Real.pi_gt_three], by linarith [Real.pi_gt_three]⟩
  have hδsin : |δ| / 2 ≤ |Real.sin δ| := by
    have hcoef : (1 : ℝ) / 2 ≤ 2 / Real.pi := (le_div_iff₀ Real.pi_pos).2
      (by linarith [Real.pi_lt_four])
    calc
      _ = 1 / 2 * |δ| := by ring
      _ ≤ 2 / Real.pi * |δ| := mul_le_mul_of_nonneg_right hcoef (abs_nonneg _)
      _ ≤ _ := Real.mul_abs_le_abs_sin hδ
  have hf : 1 ≤ 2 * D * Real.sin M := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hD) (sub_nonneg.mpr hM)]
  have hgap : |(τ - σ) - phase (x - y)| / 4 = |δ| / 2 := by
    have he : (τ - σ) - phase (x - y) = 2 * δ := by dsimp [δ, θ, H, phase]; ring
    rw [he, abs_mul, abs_of_pos (by norm_num : (0 : ℝ) < 2)]
    ring
  intro t u
  let w := midNormal m H
  let z := atParam (flag x τ) t - atParam (flag y σ) u
  change (|(τ - σ) - phase (x - y)| / 4) ^ 2 ≤ dot z z
  have hp : dot w z = -(2 * D * Real.sin M) * Real.sin δ := by
    have hx : x = m + H := by dsimp [m, H]; ring
    have hy : y = m + (-H) := by dsimp [m, H]; ring
    have hp₁ := normal_axis_projection m H τ t
    have hp₂ := normal_axis_projection m (-H) σ u
    rw [← hx] at hp₁
    rw [← hy, Real.cos_neg, Real.sin_neg] at hp₂
    change dot (midNormal m H) (atParam (flag x τ) t) = _ at hp₁
    have hw : midNormal m (-H) = w := by simp [w, midNormal, Real.cos_neg]
    rw [hw] at hp₂
    calc
      _ = dot w (atParam (flag x τ) t) - dot w (atParam (flag y σ) u) := by
        dsimp [z, dot]
        ring
      _ = D * (Real.cos (τ - θ) - Real.cos (σ + θ)) := by
        rw [hp₁, hp₂, Real.cos_sub, Real.cos_add]
        linear_combination (Real.cos σ - Real.cos τ) * hdc -
          (Real.sin τ + Real.sin σ) * hds
      _ = _ := by
        have ha : τ - θ = M + δ := by dsimp [M, δ]; ring
        have hb : σ + θ = M - δ := by dsimp [M, δ]; ring
        rw [ha, hb, Real.cos_add M δ, Real.cos_sub M δ]
        ring
  have hab : |δ| / 2 ≤ |dot w z| := by
    rw [hp, abs_mul, abs_neg, abs_of_nonneg (show 0 ≤ 2 * D * Real.sin M by linarith)]
    calc
      _ ≤ |Real.sin δ| := hδsin
      _ = 1 * |Real.sin δ| := (one_mul _).symm
      _ ≤ _ := mul_le_mul_of_nonneg_right hf (abs_nonneg _)
  rw [hgap]
  calc
    _ ≤ |dot w z| ^ 2 := by
      nlinarith [mul_nonneg (sub_nonneg.mpr hab)
        (show 0 ≤ |dot w z| + |δ| / 2 by positivity)]
    _ = (dot w z) ^ 2 := sq_abs _
    _ ≤ _ := projection_sq_le _ _ (normal_sq_le_one m H)

abbrev Label (k : ℕ) :=
  Fin (91 ^ (4 * k)) × Word91 (4 * k) × Fin (91 ^ (9 * k))

def longitudeIndex {k : ℕ} (a : Label k) : ℕ := a.1.val
def heightIndex {k : ℕ} (a : Label k) : ℕ := index91 (4 * k) a.2.1 a.2.2.val

theorem height_lt {k : ℕ} (a : Label k) : heightIndex a < 91 ^ (21 * k) := by
  have h := index91_lt (4 * k) a.2.1 a.2.2.val
  have h' : a.2.2.val + 1 ≤ 91 ^ (9 * k) := a.2.2.isLt
  calc heightIndex a < _ := h
       _ ≤ (91 ^ 3) ^ (4 * k) * 91 ^ (9 * k) := Nat.mul_le_mul_left _ h'
       _ = _ := by rw [← pow_mul, ← pow_add]; congr 1; omega

def countBase : ℕ := 14 ^ 4 * 91 ^ 21
def decayBase : ℕ := 91 ^ 21

theorem label_card (k : ℕ) : Fintype.card (Label k) = countBase ^ k := by
  simp only [Label, Fintype.card_prod, Fintype.card_fin, word91_card, countBase, mul_pow, pow_mul]
  rw [show (91 : ℕ) ^ 21 = 91 ^ 4 * (91 ^ 2) ^ 4 * 91 ^ 9 by norm_num]
  simp only [mul_pow]
  ring

/-- Integer phase mismatch is nonzero for every pair of distinct labels,
including labels having the same longitude. -/
theorem mismatch_ne {k : ℕ} (a a' : Label k) (hne : a ≠ a') :
    ((heightIndex a : ℤ) - heightIndex a') -
      ((longitudeIndex a : ℤ) - longitudeIndex a') ^ 3 ≠ 0 := by
  intro he
  let t : ℤ := (longitudeIndex a : ℤ) - longitudeIndex a'
  have heq : (heightIndex a : ℤ) - heightIndex a' = t ^ 3 := sub_eq_zero.mp he
  have hd := index91_cube (4 * k) a.2.1 a'.2.1 _ _ t heq
  have ha : (longitudeIndex a : ℤ) < (91 : ℤ) ^ (4 * k) := by exact_mod_cast a.1.isLt
  have ha' : (longitudeIndex a' : ℤ) < (91 : ℤ) ^ (4 * k) := by exact_mod_cast a'.1.isLt
  have hna : (0 : ℤ) ≤ longitudeIndex a := by positivity
  have hna' : (0 : ℤ) ≤ longitudeIndex a' := by positivity
  obtain ⟨z, hz⟩ := hd
  have hh : 0 < (91 : ℤ) ^ (4 * k) := by positivity
  have tz : t = 0 := by
    rcases lt_trichotomy z 0 with hl|hl|hl
    · have := mul_le_mul_of_nonneg_left (show z ≤ -1 by omega) hh.le
      dsimp [t] at hz
      nlinarith
    · simpa [hl] using hz
    · have := mul_le_mul_of_nonneg_left (show 1 ≤ z by omega) hh.le
      dsimp [t] at hz
      nlinarith
  have hl : a.1 = a'.1 := Fin.ext (by dsimp [t, longitudeIndex] at tz; omega)
  have hv : heightIndex a = heightIndex a' := by rw [tz] at heq; omega
  have hp : (a.2.1, a.2.2.val) = (a'.2.1, a'.2.2.val) :=
    index91_injective (4 * k) hv
  apply hne
  refine Prod.ext hl (Prod.ext ?_ ?_)
  · exact congrArg (fun p : Word91 (4 * k) × ℕ => p.1) hp
  · exact Fin.ext (congrArg (fun p : Word91 (4 * k) × ℕ => p.2) hp)

/-- The mesh and the reduced height scale at level k. -/
def mesh (κ : ℝ) (k : ℕ) := κ / (91 : ℝ) ^ (7 * k)
def pitch (κ : ℝ) (k : ℕ) := b * (mesh κ k) ^ 3
def lon (κ : ℝ) {k : ℕ} (a : Label k) := (longitudeIndex a : ℝ) * mesh κ k
def angle (κ : ℝ) {k : ℕ} (a : Label k) :=
  Real.pi / 2 + c * lon κ a + (heightIndex a : ℝ) * pitch κ k

/-- Index ranges and the seventh-power error budget, uniform in k.
Use |Δlon| ≤ κ/91^(3k) and pitch = b κ³/91^(21k). -/
theorem choose_mesh (K : ℝ) (hK : 0 < K) :
    ∃ κ : ℝ, 0 < κ ∧ ∀ k (a a' : Label k),
      |lon κ a - lon κ a'| ≤ 1 / 4 ∧ |angle κ a - Real.pi / 2| ≤ 1 / 4 ∧
      K * |lon κ a - lon κ a'| ^ 7 ≤ pitch κ k / 4 := by
  let κ := min (1 / 16 : ℝ) (b / (4 * K))
  have hb := b_pos
  have hκ : 0 < κ := lt_min (by norm_num) (by positivity)
  have hκs : κ ≤ 1 / 16 := min_le_left _ _
  have hκb : κ * (4 * K) ≤ b :=
    (le_div_iff₀ (by positivity : 0 < 4 * K)).mp (min_le_right _ _)
  have hκ1 : κ ≤ 1 := by linarith
  have h4 : κ ^ 4 ≤ κ := by
    calc κ ^ 4 = κ * κ ^ 3 := by ring
         _ ≤ κ * 1 := mul_le_mul_of_nonneg_left (pow_le_one₀ hκ.le hκ1) hκ.le
         _ = κ := mul_one _
  have hK4 : K * κ ^ 4 ≤ b / 4 := by
    have := mul_le_mul_of_nonneg_left h4 hK.le
    linarith
  have hc : 0 < c := Real.sqrt_pos.2 (by norm_num)
  have hc1 : c ≤ 1 := by nlinarith [cs.1]
  have hb1 : b ≤ 1 := by unfold b; rw [cs.1]; linarith
  refine ⟨κ, hκ, ?_⟩
  intro k a a'
  let q := (91 : ℝ) ^ k
  have hq1 : 1 ≤ q := one_le_pow₀ (by norm_num)
  have hq : 0 < q := by linarith
  have hmesh : mesh κ k = κ / q ^ 7 := by
    unfold mesh q
    rw [show 7 * k = k * 7 by omega, pow_mul]
  have he : pitch κ k = b * κ ^ 3 / q ^ 21 := by
    rw [pitch, hmesh, div_pow, ← pow_mul]
    ring
  have hx (a : Label k) : 0 ≤ lon κ a ∧ lon κ a ≤ κ / q ^ 3 := by
    have hi : (longitudeIndex a : ℝ) ≤ q ^ 4 := by
      dsimp [q]; rw [← pow_mul, show k * 4 = 4 * k by omega]
      exact_mod_cast a.1.isLt.le
    rw [lon, hmesh]
    refine ⟨by positivity, ?_⟩
    calc _ ≤ q ^ 4 * (κ / q ^ 7) := mul_le_mul_of_nonneg_right hi (by positivity)
         _ = _ := by field_simp
  have hy : 0 ≤ (heightIndex a : ℝ) * pitch κ k ∧
      (heightIndex a : ℝ) * pitch κ k ≤ b * κ ^ 3 := by
    have hj : (heightIndex a : ℝ) ≤ q ^ 21 := by
      dsimp [q]; rw [← pow_mul, show k * 21 = 21 * k by omega]
      exact_mod_cast (height_lt a).le
    rw [he]
    refine ⟨by positivity, ?_⟩
    calc _ ≤ q ^ 21 * (b * κ ^ 3 / q ^ 21) := mul_le_mul_of_nonneg_right hj (by positivity)
         _ = _ := by field_simp
  have hxa := hx a
  have hxa' := hx a'
  have hdiff : |lon κ a - lon κ a'| ≤ κ / q ^ 3 :=
    abs_le.mpr ⟨by linarith, by linarith⟩
  have hsmall : κ / q ^ 3 ≤ κ := by
    apply (div_le_iff₀ (by positivity)).mpr
    simpa using mul_le_mul_of_nonneg_left (show 1 ≤ q ^ 3 from one_le_pow₀ hq1) hκ.le
  have h3 : κ ^ 3 ≤ κ := by
    calc κ ^ 3 = κ * κ ^ 2 := by ring
         _ ≤ κ * 1 := mul_le_mul_of_nonneg_left (pow_le_one₀ hκ.le hκ1) hκ.le
         _ = κ := mul_one _
  have hby : b * κ ^ 3 ≤ κ := by
    calc _ ≤ 1 * κ ^ 3 := mul_le_mul_of_nonneg_right hb1 (by positivity)
         _ ≤ κ := by simpa using h3
  have hcx : c * lon κ a ≤ κ := by
    calc _ ≤ 1 * lon κ a := mul_le_mul_of_nonneg_right hc1 hxa.1
         _ ≤ κ := by simpa using hxa.2.trans hsmall
  refine ⟨by linarith [hdiff], ?_, ?_⟩
  · unfold angle
    apply abs_le.mpr
    constructor <;> nlinarith [hy.1, hy.2, mul_nonneg hc.le hxa.1]
  · have hh := pow_le_pow_left₀ (abs_nonneg _) hdiff 7
    calc _ ≤ K * (κ / q ^ 3) ^ 7 := mul_le_mul_of_nonneg_left hh hK.le
         _ = (K * κ ^ 4) * κ ^ 3 / q ^ 21 := by field_simp
         _ ≤ (b / 4) * κ ^ 3 / q ^ 21 := by gcongr
         _ = pitch κ k / 4 := by rw [he]; ring

theorem phase_mismatch {κ : ℝ} (hκ : 0 < κ) {k : ℕ}
    (a a' : Label k) (hne : a ≠ a') :
    pitch κ k ≤ |(angle κ a - angle κ a') - c * (lon κ a - lon κ a')-
      b * (lon κ a - lon κ a') ^ 3| := by
  let D : ℤ := ((heightIndex a : ℤ) - heightIndex a') -
    ((longitudeIndex a : ℤ) - longitudeIndex a') ^ 3
  have hD : D ≠ 0 := mismatch_ne a a' hne
  have hD' : (1 : ℝ) ≤ |(D : ℝ)| := by
    rcases lt_or_gt_of_ne hD with h|h
    · have hh : D ≤ -1 := by omega
      have : (D : ℝ) ≤ -1 := by exact_mod_cast hh
      rw [abs_of_neg (by linarith : (D : ℝ) < 0)]
      linarith
    · have hh : 1 ≤ D := by omega
      have : (1 : ℝ) ≤ (D : ℝ) := by exact_mod_cast hh
      rwa [abs_of_nonneg (by linarith : 0 ≤ (D : ℝ))]
  have hp : 0 ≤ pitch κ k := by unfold pitch mesh; have := b_pos; positivity
  have id : (angle κ a - angle κ a') - c * (lon κ a - lon κ a')-
      b * (lon κ a - lon κ a') ^ 3 = pitch κ k * (D : ℝ) := by
    simp only [angle, lon, pitch, D, Int.cast_sub, Int.cast_pow, Int.cast_natCast]
    ring
  rw [id, abs_mul, abs_of_nonneg hp]
  simpa using mul_le_mul_of_nonneg_left hD' hp

theorem level_clearance :
    ∃ C : ℝ, 0 < C ∧ ∀ k : ℕ, HasClearance (countBase ^ k) (C / (decayBase : ℝ) ^ k) := by
  obtain ⟨K, hK, herr⟩ := phase_remainder
  obtain ⟨κ, hκ, hmesh⟩ := choose_mesh K hK
  refine ⟨b * κ ^ 3 / 8, by have := b_pos; positivity, ?_⟩
  intro k
  let e : Fin (countBase ^ k) ≃ Label k :=
    (finCongr (label_card k).symm).trans (Fintype.equivFin _).symm
  let a := fun i => flag (lon κ (e i)) (angle κ (e i))
  have hs : HasClearance (countBase ^ k) (pitch κ k / 8) := by
    refine ⟨a, fun i => flag_tangent _ _, ?_⟩
    intro i j hij
    have h := hmesh k (e i) (e j)
    have h' := hmesh k (e j) (e i)
    let x := lon κ (e i) - lon κ (e j)
    let y := angle κ (e i) - angle κ (e j)
    have h1 : pitch κ k ≤ |y - c * x - b * x ^ 3| :=
      phase_mismatch hκ _ _ (fun eq => hij (e.injective eq))
    have h2 : |phase x - c * x - b * x ^ 3| ≤ pitch κ k / 4 :=
      (herr x h.1).trans h.2.2
    have h3 : |y - c * x - b * x ^ 3| ≤ |y - phase x| + |phase x - c * x - b * x ^ 3| := by
      calc |y - c * x - b * x ^ 3| = |(y - phase x) + (phase x - c * x - b * x ^ 3)| := by congr 1; ring
         _ ≤ _ := abs_add_le _ _
    have hp : 0 ≤ pitch κ k := by unfold pitch mesh; have := b_pos; positivity
    have hsmall : pitch κ k / 8 ≤ |y - phase x| / 4 := by linarith
    have hproj := flag_projection _ _ _ _ h.1 h.2.1 h'.2.1
    intro t u
    apply le_trans _ (hproj t u)
    exact pow_le_pow_left₀ (by positivity) hsmall 2
  convert hs using 1
  simp only [pitch, mesh, decayBase, Nat.cast_pow, Nat.cast_ofNat, div_pow, ← pow_mul]
  rw [show 7 * k * 3 = 21 * k by omega]
  ring

end CylinderPacking.Asymptotic
