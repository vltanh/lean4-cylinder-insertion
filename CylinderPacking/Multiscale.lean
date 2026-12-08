module

public import CylinderPacking.Asymptotic
public import CylinderPacking.Iteration

/-!
Nested tangent-axis packings, with the initial digit scale indexed by zero.
-/

@[expose] public noncomputable section

open Filter
open scoped BigOperators
namespace CylinderPacking.Asymptotic.Multiscale
open CylinderPacking.CubeDigits
open CylinderPacking.Asymptotic

def order (k : ℕ) : ℕ → ℕ
  | 0 => k
  | l + 1 => 5 * order k l + 1

/-- A stream of digit scales. The geometric proof uses only the lower
growth inequality, so the same proof applies to finite backward schedules. -/
structure Stream where
  stage : ℕ → ℕ
  gap : ∀ l, 5 * stage l + 1 ≤ stage (l + 1)

namespace Variable
abbrev order (k : Stream) := k.stage

def previous (k : Stream) : ℕ → ℕ
  | 0 => 0
  | l + 1 => order k l

def highDigits (m p : ℕ) := 21 * (m - p) - 1 - 12 * m

/-- At level m the low 12m base-91 digits are encoded by 4m restricted
radix-91³ digits; the remaining high digits are unrestricted. -/
abbrev Block (m p : ℕ) :=
  Fin (91 ^ (4 * m)) × Word91 (4 * m) × Fin (91 ^ (highDigits m p))

def whole {m p : ℕ} (a : Block m p) : Label m :=
  (a.1, a.2.1, ⟨a.2.2.val, by
    apply lt_of_lt_of_le a.2.2.isLt
    apply Nat.pow_le_pow_right (by decide)
    unfold highDigits
    omega⟩)

theorem whole_inj {m p : ℕ} : Function.Injective (@whole m p) := by
  rintro ⟨i, w, a⟩ ⟨j, z, b'⟩ h
  have hi := congrArg Prod.fst h
  have hw := congrArg (fun v : Label m => v.2.1) h
  have hz := congrArg (fun v : Label m => v.2.2.val) h
  exact Prod.ext hi (Prod.ext hw (Fin.ext hz))

abbrev Code (L : ℕ) (k : Stream) := (l : Fin L) → Block (order k l.val) (previous k l.val)

def stepX {L : ℕ} {k : Stream} (κ : ℝ) (a : Code L k) (l : Fin L) :=
  lon κ (whole (a l))

def stepY {L : ℕ} {k : Stream} (κ : ℝ) (a : Code L k) (l : Fin L) :=
  (heightIndex (whole (a l)) : ℝ) * pitch κ (order k l.val)

def sumX {L : ℕ} {k : Stream} (κ : ℝ) (a : Code L k) := ∑ l, stepX κ a l
def sumY {L : ℕ} {k : Stream} (κ : ℝ) (a : Code L k) := ∑ l, stepY κ a l
def tau {L : ℕ} {k : Stream} (κ : ℝ) (a : Code L k) :=
  Real.pi / 2 + c * sumX κ a + sumY κ a

def tail {L : ℕ} (f : Fin L → ℝ) (l : Fin L) :=
  ∑ t, if l < t then f t else 0

def g (t : ℝ) := phase t - c * t

private theorem first_difference {L : ℕ} {T : Fin L → Type*}
    {a b' : ∀ t, T t} (hne : a ≠ b') :
    ∃ l : Fin L, a l ≠ b' l ∧ ∀ t < l, a t = b' t := by
  classical
  let F := Finset.univ.filter (fun t => a t ≠ b' t)
  have he : F.Nonempty := by
    by_contra h
    apply hne
    funext t
    by_contra hd
    exact h ⟨t, Finset.mem_filter.mpr ⟨Finset.mem_univ _, hd⟩⟩
  let l := F.min' he
  have hl := F.min'_mem he
  refine ⟨l, (Finset.mem_filter.mp hl).2, ?_⟩
  intro t ht
  by_contra hd
  exact (not_le_of_gt ht) (F.min'_le t (Finset.mem_filter.mpr ⟨Finset.mem_univ _, hd⟩))

private theorem sum_from_first {L : ℕ} (f : Fin L → ℝ) (l : Fin L)
    (hz : ∀ t < l, f t = 0) : (∑ t, f t) = f l + tail f l := by
  classical
  have ht (t : Fin L) : f t = (if t = l then f l else 0) +
      (if l < t then f t else 0) := by
    rcases lt_trichotomy t l with h|h|h
    · simp [h.ne, not_lt.mpr h.le, hz t h]
    · simp [h]
    · simp [h.ne', h]
  calc
    (∑ t, f t) = ∑ t, ((if t = l then f l else 0) + (if l < t then f t else 0)) :=
      Finset.sum_congr rfl (fun t _ => ht t)
    _ = _ := by simp [tail, Finset.sum_add_distrib]

/-- Reverse triangle inequality at the first differing block. -/
theorem stable_first {γ h v ξ ζ : ℝ} (hγ : 0 ≤ γ)
    (head : 3 * γ / 4 ≤ |v - g h|)
    (heightTail : |ζ| ≤ 2 * γ / 91)
    (phaseTail : |g (h + ξ) - g h| ≤ 32 * γ / (91 : ℝ) ^ 3) :
    γ / 2 ≤ |(v + ζ) - g (h + ξ)| := by
  have h₁ : |v - g h| ≤ |(v + ζ) - g (h + ξ)| + |g (h + ξ) - g h| + |ζ| := by
    calc
      |v - g h| = |((v + ζ) - g (h + ξ) + (g (h + ξ) - g h)) + (-ζ)| := by congr 1; ring
      _ ≤ |(v + ζ) - g (h + ξ) + (g (h + ξ) - g h)| + |-ζ| := abs_add_le _ _
      _ ≤ _ := by rw [abs_neg]; linarith [abs_add_le ((v + ζ) - g (h + ξ)) (g (h + ξ) - g h)]
  norm_num at phaseTail
  linarith

/-- The one-level nonzero integer and Taylor remainder give the discrepancy
at the head block. This is reused with smaller high-digit ranges. -/
theorem head_gap {L : ℕ} {k : Stream} {κ K : ℝ} (hκ : 0 < κ)
    (a b' : Code L k) (l : Fin L) (hne : a l ≠ b' l)
    (hTaylor : ∀ x : ℝ, |x| ≤ 1 / 4 → |phase x - c * x - b * x ^ 3| ≤ K * |x| ^ 7)
    (hh : |stepX κ a l - stepX κ b' l| ≤ 1 / 4)
    (budget : K * |stepX κ a l - stepX κ b' l| ^ 7 ≤ pitch κ (order k l.val) / 4) :
    3 * pitch κ (order k l.val) / 4 ≤
      |(stepY κ a l - stepY κ b' l) - g (stepX κ a l - stepX κ b' l)| := by
  let x := stepX κ a l - stepX κ b' l
  let y := stepY κ a l - stepY κ b' l
  have h := phase_mismatch hκ (whole (a l)) (whole (b' l))
    (fun he => hne (whole_inj he))
  have h₁ : pitch κ (order k l.val) ≤ |y - b * x ^ 3| := by
    convert h using 1; simp only [angle, x, y, stepX, stepY]; ring_nf
  have h₂ : |g x - b * x ^ 3| ≤ pitch κ (order k l.val) / 4 := (hTaylor x hh).trans budget
  have h₃ : |y - b * x ^ 3| ≤ |y - g x| + |g x - b * x ^ 3| := by
    rw [show y - b * x ^ 3 = (y - g x) + (g x - b * x ^ 3) by ring]
    exact abs_add_le _ _
  change 3 * pitch κ (order k l.val) / 4 ≤ |y - g x|
  linarith

private def aperture (κ : ℝ) (m : ℕ) : ℝ := κ / (91 : ℝ) ^ (3 * m)

private theorem phase_derivative_size (t : ℝ) (ht : |t| ≤ 1 / 4) :
    |6 * c / (5 + Real.cos t) - c| ≤ 4 * b * t ^ 2 := by
  have hc : 0 ≤ c := Real.sqrt_nonneg _
  have hb : b = c / 36 := by unfold b; rw [cs.1]; ring
  have hcos : 0 < Real.cos t := Real.cos_pos_of_le_one (by linarith)
  have hd : 0 < 5 + Real.cos t := by linarith
  have hid : 6 * c / (5 + Real.cos t) - c = c * (1 - Real.cos t) / (5 + Real.cos t) := by
    field_simp [hd.ne']; ring
  have hn : 0 ≤ c * (1 - Real.cos t) / (5 + Real.cos t) :=
    div_nonneg (mul_nonneg hc (sub_nonneg.mpr (Real.cos_le_one t))) hd.le
  rw [hid, abs_of_nonneg hn, hb]
  apply (div_le_iff₀ hd).2
  have hnum : c * (1 - Real.cos t) ≤ c * (t ^ 2 / 2) :=
    mul_le_mul_of_nonneg_left (by linarith [Real.one_sub_sq_div_two_le_cos (x := t)]) hc
  have hprod := mul_le_mul_of_nonneg_left
    (show (9 : ℝ) / 2 ≤ 5 + Real.cos t by linarith) (show 0 ≤ c * t ^ 2 by positivity)
  nlinarith

/-- Control the nonlinear phase along the entire tail segment. -/
private theorem phase_tail_mvt {U h ξ : ℝ} (hU : 0 ≤ U)
    (window : 2 * U ≤ 1 / 4) (hh : |h| ≤ U) (hξ : |ξ| ≤ U) :
    |g (h + ξ) - g h| ≤ 16 * b * U ^ 2 * |ξ| := by
  let I := Set.Icc (-(2 * U)) (2 * U)
  let G := fun t => 6 * c / (5 + Real.cos t) - c
  have inside {t : ℝ} (ht : t ∈ I) : |t| ≤ 2 * U := abs_le.mpr ht
  have derivs : ∀ t ∈ I, HasDerivWithinAt g (G t) I t := by
    intro t ht
    have hd := (phase_hasDeriv_local t ((inside ht).trans window)).sub
      ((hasDerivAt_id t).const_mul c)
    convert hd.hasDerivWithinAt (s := I) using 1
    · funext z
      rfl
    · simp [G]
  have bounds : ∀ t ∈ I, ‖G t‖ ≤ 16 * b * U ^ 2 := by
    intro t ht
    have ht' := inside ht
    have hsq : t ^ 2 ≤ (2 * U) ^ 2 := by
      simpa [sq_abs] using pow_le_pow_left₀ (abs_nonneg t) ht' 2
    rw [Real.norm_eq_abs]
    calc
      _ ≤ 4 * b * t ^ 2 := phase_derivative_size t (ht'.trans window)
      _ ≤ 4 * b * (2 * U) ^ 2 := mul_le_mul_of_nonneg_left hsq (by have := b_pos; positivity)
      _ = _ := by ring
  have hl : h ∈ I := abs_le.mp (show |h| ≤ 2 * U by linarith)
  have hr : h + ξ ∈ I := abs_le.mp ((abs_add_le _ _).trans (by linarith))
  have hmv := (convex_Icc (-(2 * U)) (2 * U)).norm_image_sub_le_of_norm_hasDerivWithin_le
    derivs bounds hl hr
  simpa only [Real.norm_eq_abs, add_sub_cancel_left] using hmv

private theorem aperture_product (κ : ℝ) (m : ℕ) :
    32 * b * (aperture κ m) ^ 2 * aperture κ (5 * m + 1) = 32 * pitch κ m / (91 : ℝ) ^ 3 := by
  let q := (91 : ℝ) ^ m
  have hu : aperture κ m = κ / q ^ 3 := by
    unfold aperture q; rw [show 3 * m = m * 3 by omega, pow_mul]
  have hv : aperture κ (5 * m + 1) = κ / (q ^ 15 * 91 ^ 3) := by
    unfold aperture q; rw [show 3 * (5 * m + 1) = m * 15 + 3 by omega, pow_add, pow_mul]
  have hp : pitch κ m = b * (κ / q ^ 7) ^ 3 := by
    unfold pitch mesh q; rw [show 7 * m = m * 7 by omega, pow_mul]
  have hq : 0 < q := by dsimp [q]; positivity
  rw [hu, hv, hp]
  field_simp [hq.ne']

private def capY (κ : ℝ) (p : ℕ) := (b * κ ^ 3 / 91) / (91 : ℝ) ^ (21 * p)

private theorem pitch_normal (κ : ℝ) (m : ℕ) :
    pitch κ m = b * κ ^ 3 / (91 : ℝ) ^ (21 * m) := by
  simp only [pitch, mesh, div_pow, ← pow_mul]
  rw [show 7 * m * 3 = 21 * m by omega]
  ring

private theorem step_horizontal {L : ℕ} {k : Stream} {κ : ℝ} (hκ : 0 < κ)
    (a : Code L k) (l : Fin L) :
    0 ≤ stepX κ a l ∧ stepX κ a l ≤ aperture κ (order k l.val) := by
  let m := order k l.val
  have hi : ((a l).1.val : ℝ) ≤ (91 : ℝ) ^ (4 * m) := by exact_mod_cast (a l).1.isLt.le
  change 0 ≤ ((a l).1.val : ℝ) * (κ / 91 ^ (7 * m)) ∧
    ((a l).1.val : ℝ) * (κ / 91 ^ (7 * m)) ≤ κ / 91 ^ (3 * m)
  refine ⟨by positivity, ?_⟩
  calc _ ≤ (91 : ℝ) ^ (4 * m) * (κ / 91 ^ (7 * m)) := mul_le_mul_of_nonneg_right hi (by positivity)
       _ = _ := by rw [show 7 * m = 4 * m + 3 * m by omega, pow_add]; field_simp

private theorem step_vertical {L : ℕ} {k : Stream} (hk : 0 < order k 0) {κ : ℝ} (hκ : 0 < κ)
    (a : Code L k) (l : Fin L) :
    0 ≤ stepY κ a l ∧ stepY κ a l ≤ capY κ (previous k l.val) := by
  let m := order k l.val
  let p := previous k l.val
  let u := 12 * m + highDigits m p
  have hsplit : 21 * m = u + (21 * p + 1) := by
    dsimp [u, m, p]
    cases l.val with
    | zero => simp only [previous, highDigits]; omega
    | succ n =>
      have hn : 5 * order k n + 1 ≤ order k (n + 1) := k.gap n
      simp only [previous, highDigits]
      omega
  have hh : heightIndex (whole (a l)) < 91 ^ u := by
    have hf : (a l).2.2.val + 1 ≤ 91 ^ (highDigits m p) := (a l).2.2.isLt
    calc heightIndex (whole (a l)) < (91 ^ 3) ^ (4 * m) * ((a l).2.2.val + 1) :=
           index91_lt (4 * m) (a l).2.1 (a l).2.2.val
         _ ≤ (91 ^ 3) ^ (4 * m) * 91 ^ (highDigits m p) := Nat.mul_le_mul_left _ hf
         _ = 91 ^ u := by rw [← pow_mul, ← pow_add]; congr 1; dsimp [u]; omega
  have hj : (heightIndex (whole (a l)) : ℝ) ≤ (91 : ℝ) ^ u := by exact_mod_cast hh.le
  change 0 ≤ _ * pitch κ m ∧ _ * pitch κ m ≤ capY κ p
  rw [pitch_normal]
  have hb := b_pos
  refine ⟨by positivity, ?_⟩
  calc _ ≤ (91 : ℝ) ^ u * (b * κ ^ 3 / 91 ^ (21 * m)) :=
              mul_le_mul_of_nonneg_right hj (by positivity)
       _ = capY κ p := by
         unfold capY
         rw [hsplit, pow_add, pow_succ]
         field_simp; ring

private theorem geom_range (w : ℕ → ℝ)
    (hhalf : ∀ n, 2 * w (n + 1) ≤ w n) (j L : ℕ) :
    (∑ i ∈ Finset.range L, if j ≤ i then w i else 0) ≤ 2 * w j - 2 * w (max j L) := by
  induction L with
  | zero => simp
  | succ L ih =>
    rw [Finset.sum_range_succ]
    by_cases h : j ≤ L
    · rw [ite_eq_left h, max_eq_right (show j ≤ L + 1 by omega)]
      rw [max_eq_right h] at ih
      linarith [hhalf L]
    · rw [ite_eq_right h, max_eq_left (show L + 1 ≤ j by omega)]
      rw [max_eq_left (show L ≤ j by omega)] at ih
      linarith

private theorem geom_filter {L : ℕ} (f : Fin L → ℝ) (w : ℕ → ℝ)
    (hw : ∀ n, 0 ≤ w n) (hhalf : ∀ n, 2 * w (n + 1) ≤ w n)
    (hf : ∀ i, |f i| ≤ w i.val) (j : ℕ) :
    |∑ i, if j ≤ i.val then f i else 0| ≤ 2 * w j := by
  calc _ ≤ ∑ i : Fin L, |if j ≤ i.val then f i else 0| := Finset.abs_sum_le_sum_abs _ _
       _ ≤ ∑ i : Fin L, if j ≤ i.val then w i.val else 0 := by
            apply Finset.sum_le_sum
            intro i _
            split_ifs <;> simp [hf i]
       _ = ∑ i ∈ Finset.range L, if j ≤ i then w i else 0 :=
            Fin.sum_univ_eq_sum_range (fun i => if j ≤ i then w i else 0) L
       _ ≤ _ := by linarith [geom_range w hhalf j L, hw (max j L)]

private theorem half_denominator (A : ℝ) (hA : 0 ≤ A) {i j : ℕ} (h : i + 1 ≤ j) :
    2 * (A / (91 : ℝ) ^ j) ≤ A / 91 ^ i := by
  have he : (91 : ℝ) ^ i * 91 ≤ (91 : ℝ) ^ j := by
    simpa only [pow_succ] using (pow_le_pow_right₀ (by norm_num : (1 : ℝ) ≤ 91) h)
  have hh : 2 * (91 : ℝ) ^ i ≤ (91 : ℝ) ^ j := by linarith [show 0 ≤ (91 : ℝ) ^ i by positivity]
  apply (le_div_iff₀ (by positivity)).2
  rw [show 2 * (A / (91 : ℝ) ^ j) * 91 ^ i = A * (2 * 91 ^ i) / 91 ^ j by ring]
  apply (div_le_iff₀ (by positivity)).2
  exact mul_le_mul_of_nonneg_left hh hA

private theorem finite_mesh_bounds (K : ℝ) (hK : 0 < K) :
    ∃ κ : ℝ, 0 < κ ∧ ∀ (L : ℕ) (k : Stream), 0 < order k 0 → ∀ a b' : Code L k,
      |sumX κ a - sumX κ b'| ≤ 1 / 4 ∧ |tau κ a - Real.pi / 2| ≤ 1 / 4 ∧
      ∀ l : Fin L,
        let X := fun t => stepX κ a t - stepX κ b' t
        let Y := fun t => stepY κ a t - stepY κ b' t
        let m := order k l.val
        |X l| ≤ aperture κ m ∧ 2 * aperture κ m ≤ 1 / 4 ∧
        K * |X l| ^ 7 ≤ pitch κ m / 4 ∧ |tail Y l| ≤ 2 * pitch κ m / 91 ∧
        |tail X l| ≤ 2 * aperture κ (5 * m + 1) ∧
        2 * aperture κ (5 * m + 1) ≤ aperture κ m := by
  classical
  let κ := min (1 / 64 : ℝ) (b / (4 * K))
  have hb := b_pos
  have hκ : 0 < κ := lt_min (by norm_num) (by positivity)
  have hκs : κ ≤ 1 / 64 := min_le_left _ _
  have hκ1 : κ ≤ 1 := by linarith
  have hKb : κ * (4 * K) ≤ b := (le_div_iff₀ (by positivity)).mp (min_le_right _ _)
  have hK4 : K * κ ^ 4 ≤ b / 4 := by
    have hle : κ ^ 4 ≤ κ := by
      calc κ ^ 4 = κ * κ ^ 3 := by ring
           _ ≤ κ * 1 := mul_le_mul_of_nonneg_left (pow_le_one₀ hκ.le hκ1) hκ.le
           _ = _ := mul_one _
    linarith [mul_le_mul_of_nonneg_left hle hK.le]
  have hc : 0 ≤ c := Real.sqrt_nonneg _
  have hc1 : c ≤ 1 := by nlinarith [cs.1]
  have hb1 : b ≤ 1 := by unfold b; rw [cs.1]; linarith
  refine ⟨κ, hκ, ?_⟩
  intro L k hk a a'
  let W := fun i => aperture κ (order k i)
  let Z := fun i => capY κ (previous k i)
  have wpos (i) : 0 ≤ W i := by unfold W aperture; positivity
  have zpos (i) : 0 ≤ Z i := by unfold Z capY; positivity
  have wh (i) : 2 * W (i + 1) ≤ W i := by
    apply half_denominator _ hκ.le
    have hi : 5 * order k i + 1 ≤ order k (i + 1) := k.gap i
    omega
  have zh (i) : 2 * Z (i + 1) ≤ Z i := by
    apply half_denominator _ (by positivity)
    cases i with
    | zero => simp only [previous]; omega
    | succ i =>
      have hi : 5 * order k i + 1 ≤ order k (i + 1) := k.gap i
      simp only [previous]
      omega
  let X := fun t : Fin L => stepX κ a t - stepX κ a' t
  let Y := fun t : Fin L => stepY κ a t - stepY κ a' t
  have hx (i : Fin L) : |X i| ≤ W i.val := by
    obtain ⟨ha, ha'⟩ := step_horizontal hκ a i
    obtain ⟨hb'', hb'⟩ := step_horizontal hκ a' i
    exact abs_le.mpr ⟨by dsimp [X, W]; linarith, by dsimp [X, W]; linarith⟩
  have hy (i : Fin L) : |Y i| ≤ Z i.val := by
    obtain ⟨ha, ha'⟩ := step_vertical hk hκ a i
    obtain ⟨hb'', hb'⟩ := step_vertical hk hκ a' i
    exact abs_le.mpr ⟨by dsimp [Y, Z]; linarith, by dsimp [Y, Z]; linarith⟩
  have wmax (i) : W i ≤ κ := by
    apply (div_le_iff₀ (by positivity : 0 < (91 : ℝ) ^ (3 * order k i))).2
    simpa using mul_le_mul_of_nonneg_left (one_le_pow₀ (by norm_num : (1 : ℝ) ≤ 91)
      (n:=3 * order k i)) hκ.le
  have xm : |sumX κ a - sumX κ a'| ≤ 2 * κ := by
    have hm := geom_filter X W wpos wh hx 0
    simp only [Nat.zero_le, ite_true] at hm
    rw [sumX, sumX, ← Finset.sum_sub_distrib]
    exact hm.trans (by linarith [wmax 0])
  have xa : 0 ≤ sumX κ a := Finset.sum_nonneg (fun i _ => (step_horizontal hκ a i).1)
  have ya : 0 ≤ sumY κ a := Finset.sum_nonneg (fun i _ => (step_vertical hk hκ a i).1)
  have xb : sumX κ a ≤ 2 * κ := by
    have h := geom_filter (stepX κ a) W wpos wh (fun i => by
      rw [abs_of_nonneg (step_horizontal hκ a i).1]; exact (step_horizontal hκ a i).2) 0
    simp only [Nat.zero_le, ite_true] at h
    exact (le_abs_self _).trans (h.trans (by linarith [wmax 0]))
  have yb : sumY κ a ≤ 2 * b * κ ^ 3 / 91 := by
    have h := geom_filter (stepY κ a) Z zpos zh (fun i => by
      rw [abs_of_nonneg (step_vertical hk hκ a i).1]; exact (step_vertical hk hκ a i).2) 0
    simp only [Nat.zero_le, ite_true] at h
    exact (le_abs_self _).trans (h.trans (by simp [Z, capY, previous]; ring_nf; linarith))
  have hyub : b * κ ^ 3 ≤ κ := by
    calc b * κ ^ 3 ≤ 1 * κ ^ 3 := mul_le_mul_of_nonneg_right hb1 (by positivity)
         _ = κ * κ ^ 2 := by ring
         _ ≤ κ * 1 := mul_le_mul_of_nonneg_left (pow_le_one₀ hκ.le hκ1) hκ.le
         _ = κ := mul_one _
  refine ⟨by linarith, ?_, ?_⟩
  · unfold tau
    apply abs_le.mpr
    have hcx := mul_le_mul_of_nonneg_right hc1 xa
    constructor <;> nlinarith [mul_nonneg hc xa]
  · intro l
    let m := order k l.val
    let γ := pitch κ m
    have htsX : |tail X l| ≤ 2 * W (l.val + 1) := by
      simpa only [tail, Nat.succ_le_iff, Fin.lt_def] using geom_filter X W wpos wh hx (l.val + 1)
    have htsY : |tail Y l| ≤ 2 * Z (l.val + 1) := by
      simpa only [tail, Nat.succ_le_iff, Fin.lt_def] using geom_filter Y Z zpos zh hy (l.val + 1)
    have hyγ : 2 * Z (l.val + 1) = 2 * γ / 91 := by
      simp only [Z, capY, previous, γ, m, pitch_normal]
      ring
    have herr : K * |X l| ^ 7 ≤ γ / 4 := by
      have hh := pow_le_pow_left₀ (abs_nonneg _) (hx l) 7
      calc _ ≤ K * (W l.val) ^ 7 := mul_le_mul_of_nonneg_left hh hK.le
           _ = (K * κ ^ 4) * κ ^ 3 / (91 : ℝ) ^ (21 * m) := by
                 simp only [W, aperture, div_pow, ← pow_mul, m]
                 rw [show 3 * order k l.val * 7 = 21 * order k l.val by omega]; ring
           _ ≤ (b / 4) * κ ^ 3 / (91 : ℝ) ^ (21 * m) := by gcongr
           _ = γ / 4 := by rw [show γ = b * κ ^ 3 / 91 ^ (21 * m) from pitch_normal _ _]; ring
    have hnext : W (l.val + 1) ≤ aperture κ (5 * m + 1) := by
      apply div_le_div_of_nonneg_left hκ.le (by positivity)
      apply pow_le_pow_right₀ (by norm_num : (1 : ℝ) ≤ 91)
      have h : 5 * order k l.val + 1 ≤ order k (l.val + 1) := k.gap l.val
      change 3 * (5 * order k l.val + 1) ≤ 3 * order k (l.val + 1)
      omega
    have half : 2 * aperture κ (5 * m + 1) ≤ aperture κ m := by
      apply half_denominator _ hκ.le
      omega
    exact ⟨hx l, by linarith [wmax l.val], herr, htsY.trans hyγ.le,
      htsX.trans (by linarith), half⟩

theorem mesh_and_tails (K : ℝ) (hK : 0 < K) :
    ∃ κ : ℝ, 0 < κ ∧ ∀ (L : ℕ) (k : Stream), 0 < order k 0 → ∀ a b' : Code L k,
      |sumX κ a - sumX κ b'| ≤ 1 / 4 ∧ |tau κ a - Real.pi / 2| ≤ 1 / 4 ∧
      ∀ l : Fin L,
        let X := fun t => stepX κ a t - stepX κ b' t
        let Y := fun t => stepY κ a t - stepY κ b' t
        let γ := pitch κ (order k l.val)
        |X l| ≤ 1 / 4 ∧ K * |X l| ^ 7 ≤ γ / 4 ∧ |tail Y l| ≤ 2 * γ / 91 ∧
        |g (X l + tail X l) - g (X l)| ≤ 32 * γ / (91 : ℝ) ^ 3 := by
  obtain ⟨κ, hκ, bounds⟩ := finite_mesh_bounds K hK
  refine ⟨κ, hκ, ?_⟩
  intro L k hk a b'
  obtain ⟨hx, hτ, all⟩ := bounds L k hk a b'
  refine ⟨hx, hτ, ?_⟩
  intro l
  let X := fun t => stepX κ a t - stepX κ b' t
  let m := order k l.val
  obtain ⟨hh, window, budget, height, tailBound, small⟩ := all l
  have hu : 0 ≤ aperture κ m := by unfold aperture; positivity
  refine ⟨by linarith, budget, height, ?_⟩
  calc
    _ ≤ 16 * b * (aperture κ m) ^ 2 * |tail X l| :=
      phase_tail_mvt hu window hh (tailBound.trans small)
    _ ≤ 16 * b * (aperture κ m) ^ 2 * (2 * aperture κ (5 * m + 1)) :=
      mul_le_mul_of_nonneg_left tailBound (by have := b_pos; positivity)
    _ = 32 * b * (aperture κ m) ^ 2 * aperture κ (5 * m + 1) := by ring
    _ = _ := aperture_product κ m

private theorem order_mono (k : Stream) : Monotone (order k) := by
  apply monotone_nat_of_le_succ
  intro n
  have h : 5 * order k n + 1 ≤ order k (n + 1) := k.gap n
  omega

private theorem pitch_anti {κ : ℝ} (hκ : 0 < κ) {k j : ℕ} (h : k ≤ j) :
    pitch κ j ≤ pitch κ k := by
  have hpow : (91 : ℝ) ^ (7 * k) ≤ (91 : ℝ) ^ (7 * j) :=
    pow_le_pow_right₀ (by norm_num) (by omega)
  have hm : mesh κ j ≤ mesh κ k :=
    div_le_div_of_nonneg_left hκ.le (by positivity) hpow
  unfold pitch
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by unfold mesh; positivity) hm 3) b_pos.le

theorem nested_levels :
    ∃ κ : ℝ, 0 < κ ∧ ∀ (L : ℕ) (k : Stream), 0 < L → 0 < order k 0 →
      HasClearance (Fintype.card (Code L k)) (pitch κ (order k (L - 1)) / 8) := by
  classical
  obtain ⟨K, hK, hTaylor⟩ := phase_remainder
  obtain ⟨κ, hκ, est⟩ := mesh_and_tails K hK
  refine ⟨κ, hκ, ?_⟩
  intro L k hL hk
  let e := (Fintype.equivFin (Code L k)).symm
  refine ⟨fun i => flag (sumX κ (e i)) (tau κ (e i)), fun _ => flag_tangent _ _, ?_⟩
  intro i j hij
  let a := e i
  let b' := e j
  obtain ⟨l, hd, earlier⟩ := first_difference (a:=a) (b':=b') (fun eq => hij (e.injective eq))
  let X := fun t => stepX κ a t - stepX κ b' t
  let Y := fun t => stepY κ a t - stepY κ b' t
  have sx : sumX κ a - sumX κ b'=X l + tail X l := by
    unfold sumX
    rw [← Finset.sum_sub_distrib]
    apply sum_from_first
    intro t ht
    simp [stepX, earlier t ht]
  have sy : sumY κ a - sumY κ b'=Y l + tail Y l := by
    unfold sumY
    rw [← Finset.sum_sub_distrib]
    apply sum_from_first
    intro t ht
    simp [stepY, earlier t ht]
  obtain ⟨hwindow, ha, allEst⟩ := est L k hk a b'
  obtain ⟨hx, hbudget, hyTail, hgTail⟩ := allEst l
  have hγ : 0 ≤ pitch κ (order k l.val) := by unfold pitch mesh; have := b_pos; positivity
  have hstable := stable_first hγ (head_gap hκ a b' l hd hTaylor hx hbudget) hyTail hgTail
  have hs : pitch κ (order k l.val) / 2 ≤ |(sumY κ a - sumY κ b') - g (sumX κ a - sumX κ b')| := by
    rw [sx, sy]; exact hstable
  have hlast := pitch_anti hκ (order_mono k (show l.val ≤ L - 1 by omega))
  have hD : pitch κ (order k (L - 1)) / 8 ≤ |(tau κ a - tau κ b') - phase (sumX κ a - sumX κ b')| / 4 := by
    have he : (tau κ a - tau κ b') - phase (sumX κ a - sumX κ b') =
        (sumY κ a - sumY κ b') - g (sumX κ a - sumX κ b') := by unfold tau g; ring
    rw [he]; linarith
  have hpr := flag_projection _ _ _ _ hwindow ha (est L k hk b' a).2.1
  intro t u
  exact (pow_le_pow_left₀ (by unfold pitch mesh; have := b_pos; positivity) hD 2).trans (hpr t u)

private def width91 (k : Stream) (l : ℕ) : ℕ :=
  12 * order k l + highDigits (order k l) (previous k l)

private theorem block_card_raw (m p : ℕ) :
    Fintype.card (Block m p) = 91 ^ (12 * m + highDigits m p) * 14 ^ (4 * m) := by
  classical
  simp only [Block, Fintype.card_prod, Fintype.card_fin, word91_card, mul_pow, ← pow_mul]
  rw [show 12 * m + highDigits m p = (4 * m + 2 * (4 * m)) + highDigits m p by omega]
  rw [pow_add, pow_add]
  ring

/-- This spelling of the exponent identity keeps natural subtraction out
of the telescope; it also checks that the requested high range exists. -/
private theorem width91_budget (k : Stream) (l : ℕ) (hk : 0 < order k 0) :
    width91 k l + 1 + 21 * previous k l = 21 * order k l := by
  cases l with
  | zero =>
    simp only [width91, highDigits, previous]
    omega
  | succ l =>
    have h : 5 * order k l + 1 ≤ order k (l + 1) := k.gap l
    simp only [width91, highDigits, previous]
    omega

private theorem width91_sum (k : Stream) (t : ℕ) (hk : 0 < order k 0) :
    (∑ l ∈ Finset.range (t + 1), width91 k l) + (t + 1) = 21 * order k t := by
  induction t with
  | zero =>
    simpa [previous] using width91_budget k 0 hk
  | succ t ih =>
    rw [Finset.sum_range_succ]
    have ht := width91_budget k (t + 1) hk
    simp only [previous] at ht
    omega

private theorem block_product (L : ℕ) (k : Stream) :
    (∏ l ∈ Finset.range L, Fintype.card (Block (order k l) (previous k l))) =
      91 ^ (∑ l ∈ Finset.range L, width91 k l) *
      14 ^ (4*∑ l ∈ Finset.range L, order k l) := by
  induction L with
  | zero => simp
  | succ L ih =>
    rw [Finset.prod_range_succ, ih, block_card_raw]
    change _ * (91 ^ (width91 k L) * 14 ^ (4 * order k L)) = _
    simp only [Finset.sum_range_succ, Nat.mul_add, pow_add]
    ring

/-- Exact cardinality of all block sequences. -/
theorem code_card (L : ℕ) (k : Stream) (hL : 0 < L) (hk : 0 < order k 0) :
    Fintype.card (Code L k) = 91 ^ (21 * order k (L - 1) - L) *
        14 ^ (4*∑ l ∈ Finset.range L, order k l) := by
  classical
  have hsum : (∑ l ∈ Finset.range L, width91 k l) = 21 * order k (L - 1) - L := by
    cases L with
    | zero => omega
    | succ t =>
      have h := width91_sum k t hk
      simpa only [Nat.succ_sub_one] using (show
        (∑ l ∈ Finset.range (t + 1), width91 k l) = 21 * order k t - (t + 1) by omega)
  calc
    Fintype.card (Code L k) =
        ∏ l : Fin L, Fintype.card (Block (order k l.val) (previous k l.val)) := by
          unfold Code
          rw [Fintype.card_pi]
    _ = ∏ l ∈ Finset.range L, Fintype.card (Block (order k l) (previous k l)) :=
        Fin.prod_univ_eq_prod_range (fun l => Fintype.card (Block (order k l) (previous k l))) L
    _ = _ := by rw [block_product, hsum]

end Variable

def fixedStream (k : ℕ) : Stream :=
  ⟨order k, fun _ => le_rfl⟩

abbrev Code (L k : ℕ) := Variable.Code L (fixedStream k)

theorem nested_levels :
    ∃ κ : ℝ, 0 < κ ∧ ∀ L k : ℕ, 0 < L → 0 < k →
      HasClearance (Fintype.card (Code L k)) (pitch κ (order k (L - 1)) / 8) := by
  obtain ⟨κ, hκ, pack⟩ := Variable.nested_levels
  exact ⟨κ, hκ, fun L k hL hk => pack L (fixedStream k) hL hk⟩

theorem code_card (L k : ℕ) (hL : 0 < L) (hk : 0 < k) :
    Fintype.card (Code L k) = 91 ^ (21 * order k (L - 1) - L) *
      14 ^ (4*∑ l ∈ Finset.range L, order k l) :=
  Variable.code_card L (fixedStream k) hL hk

def slopeSum (L : ℕ) := ∑ l ∈ Finset.range L, 5 ^ l
def growth (L : ℕ) : ℕ := 91 ^ (21 * 5 ^ (L - 1)) * 14 ^ (4 * slopeSum L)
def decay (L : ℕ) : ℕ := 91 ^ (21 * 5 ^ (L - 1))
def beta : ℝ := Real.log 14 / Real.log 91
def exponent (L : ℕ) : ℝ := 21 / (21 + 5 * beta * (1 - (1 / 5 : ℝ) ^ L))
def endpoint : ℝ := 21 / (21 + 5 * beta)

private theorem order_step (k l : ℕ) : order (k + 1) l = 5 ^ l * k + order 1 l := by
  induction l with
  | zero => simp [order]
  | succ l ih => simp only [order, ih, pow_succ]; ring

private theorem order_one_large (l : ℕ) : l + 1 ≤ order 1 l := by
  induction l with
  | zero => decide
  | succ l ih => simp only [order]; omega

private theorem pitch_eq (κ : ℝ) (j : ℕ) : pitch κ j = b * κ ^ 3 / (91 : ℝ) ^ (21 * j) := by
  simp only [pitch, mesh, div_pow, ← pow_mul]
  rw [show 7 * j * 3 = 21 * j by omega]
  ring

/-- Extract the two geometric bases from the exact count at k+1.
The identity order (k+1) l = 5^l*k + order 1 l gives the count and clearance scales. -/
theorem geometric_bases (L : ℕ) (hL : 0 < L) {κ : ℝ} (hκ : 0 < κ) :
    ∃ C : ℝ, 0 < C ∧ ∀ k : ℕ,
      growth L ^ k ≤ Fintype.card (Code L (k + 1)) ∧
      C / (decay L : ℝ) ^ k ≤ pitch κ (order (k + 1) (L - 1)) / 8 := by
  refine ⟨pitch κ (order 1 (L - 1)) / 8, by unfold pitch mesh; have := b_pos; positivity, ?_⟩
  intro k
  constructor
  · rw [code_card L (k + 1) hL (Nat.zero_lt_succ k)]
    have hsum : slopeSum L * k ≤ ∑ l ∈ Finset.range L, order (k + 1) l := by
      unfold slopeSum
      rw [Finset.sum_mul]
      apply Finset.sum_le_sum
      intro l _
      rw [order_step]
      omega
    have hl := order_one_large (L - 1)
    have hex : (21 * 5 ^ (L - 1)) * k ≤ 21 * order (k + 1) (L - 1) - L := by
      rw [order_step]
      simp only [Nat.mul_add, Nat.mul_assoc]
      omega
    simp only [growth, mul_pow, ← pow_mul]
    exact Nat.mul_le_mul (Nat.pow_le_pow_right (by decide) hex)
      (Nat.pow_le_pow_right (by decide) (by nlinarith))
  · apply le_of_eq
    rw [pitch_eq, pitch_eq, order_step k (L - 1)]
    simp only [decay, Nat.cast_pow, Nat.cast_ofNat, ← pow_mul, Nat.mul_add, pow_add]
    rw [show 21 * (5 ^ (L - 1) * k) = (21 * 5 ^ (L - 1)) * k by ring]
    field_simp

private theorem slope_identity (L : ℕ) : 4 * slopeSum L + 1 = 5 ^ L := by
  induction L with
  | zero => simp [slopeSum]
  | succ L ih =>
    simp only [slopeSum, Finset.sum_range_succ, pow_succ]
    unfold slopeSum at ih
    omega

/-- Expand logs of powers and use 4*slopeSum L = 5^L - 1. -/
theorem base_logs (L : ℕ) (hL : 0 < L) :
    1 < growth L ∧ 1 < (decay L : ℝ) ∧
    Real.log (decay L : ℝ) / Real.log (growth L : ℝ) = exponent L := by
  cases L with
  | zero => omega
  | succ l =>
    have hd : 1 < decay (l + 1) := by
      unfold decay
      exact one_lt_pow₀ (by decide) (by positivity)
    have ha : 1 < growth (l + 1) := by
      unfold growth
      exact lt_of_lt_of_le hd (Nat.le_mul_of_pos_right _ (by positivity))
    refine ⟨ha, by exact_mod_cast hd, ?_⟩
    have hs : 4 * (slopeSum (l + 1) : ℝ) + 1 = (5 : ℝ) ^ l * 5 := by
      exact_mod_cast ((slope_identity (l + 1)).trans (pow_succ 5 l))
    have hf : (1 / 5 : ℝ) ^ (l + 1) = 1 / ((5 : ℝ) ^ l * 5) := by rw [div_pow, one_pow, pow_succ]
    have h91 : 0 < Real.log 91 := Real.log_pos (by norm_num)
    have h14 : 0 < Real.log 14 := Real.log_pos (by norm_num)
    have hden : 0 < 21 * (5 : ℝ) ^ l * Real.log 91 + 4 * (slopeSum (l + 1) : ℝ) * Real.log 14 := by positivity
    simp only [decay, growth, exponent, beta, Nat.add_sub_cancel, Nat.cast_mul, Nat.cast_pow,
      Nat.cast_ofNat]
    rw [Real.log_mul (by positivity) (by positivity)]
    simp only [Real.log_pow, Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat, hf]
    have ht : 0 < (5 : ℝ) ^ l := by positivity
    have h1 : 1 ≤ (5 : ℝ) ^ l := one_le_pow₀ (by norm_num)
    have h2 : 0 ≤ 1 - 1 / ((5 : ℝ) ^ l * 5) := by
      apply sub_nonneg.mpr
      apply (div_le_iff₀ (by positivity)).2
      linarith
    have hu : 0 < 21 + 5 * (Real.log 14 / Real.log 91) * (1 - 1 / ((5 : ℝ) ^ l * 5)) := by positivity
    apply (div_eq_div_iff hden.ne' hu.ne').2
    field_simp [h91.ne', ht.ne']
    nlinarith [congrArg (fun x : ℝ => x * (5 : ℝ) ^ l * Real.log 14 * Real.log 91) hs,
                   congrArg (fun x : ℝ => x * (5 : ℝ) ^ l * Real.log 14) hs]

theorem nested_radius (L : ℕ) (hL : 0 < L) :
    ∃ C : ℝ, 0 < C ∧ ∀ᶠ n : ℕ in atTop,
      C * (n : ℝ) ^ (-(exponent L)) ≤ R n := by
  obtain ⟨κ, hκ, lev⟩ := nested_levels
  obtain ⟨C, hC, bases⟩ := geometric_bases L hL hκ
  obtain ⟨ha, hb, logs⟩ := base_logs L hL
  have hge := power_law_of_levels (A:=growth L) (B:=(decay L : ℝ)) ha hb
    ⟨C, hC, fun k => weaken (by positivity) (bases k).2
      (truncate (bases k).1 (lev L (k + 1) hL (Nat.zero_lt_succ k)))⟩
  simpa only [logs] using hge

theorem all_exponents (q : ℝ) (hq : endpoint < q) :
    ∃ C : ℝ, 0 < C ∧ ∀ᶠ n : ℕ in atTop, C * (n : ℝ) ^ (-q) ≤ R n := by
  have hb : 0 < beta := div_pos (Real.log_pos (by norm_num)) (Real.log_pos (by norm_num))
  have hp : Tendsto (fun L : ℕ => (1 / 5 : ℝ) ^ L) atTop (nhds 0) :=
    tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num) (by norm_num)
  have hd : (21 : ℝ) + 5 * beta * (1 - 0) ≠ 0 := by positivity
  have he : Tendsto exponent atTop (nhds endpoint) := by
    unfold exponent endpoint
    have h := (tendsto_const_nhds (x := (21 : ℝ))).div
      (tendsto_const_nhds.add (tendsto_const_nhds.mul (tendsto_const_nhds.sub hp))) hd
    change Tendsto (fun L : ℕ => 21 / (21 + 5 * beta * (1 - (1 / 5 : ℝ) ^ L)))
      atTop (nhds (21 / (21 + 5 * beta * (1 - 0)))) at h
    simpa only [sub_zero, mul_one] using h
  obtain ⟨L, hlt, hpos⟩ := (((tendsto_order.1 he).2 q hq).and (eventually_gt_atTop 0)).exists
  obtain ⟨C, hC, h⟩ := nested_radius L hpos
  refine ⟨C, hC, ?_⟩
  filter_upwards [h, eventually_ge_atTop 1] with n hn hn1
  apply le_trans _ hn
  apply mul_le_mul_of_nonneg_left _ hC.le
  exact Real.rpow_le_rpow_of_exponent_le (by exact_mod_cast hn1) (by linarith)

/-- The depth-three exponent is below 22/25. -/
theorem three_level_exponent : exponent 3 < 22 / 25 := by
  have hpow : (91 : ℝ) ^ 7 < 14 ^ 12 := by norm_num
  have hl := Real.log_lt_log (by positivity) hpow
  rw [Real.log_pow, Real.log_pow] at hl
  have h91 : 0 < Real.log 91 := Real.log_pos (by norm_num)
  have hb : 7 / 12 < beta := by
    unfold beta
    apply (lt_div_iff₀ h91).2
    norm_num at hl
    linarith
  unfold exponent
  norm_num
  rw [div_lt_div_iff₀ (by linarith : 0 < 21 + 5 * beta * (124 / 125)) (by norm_num)]
  linarith

theorem radius_twenty_two_twenty_fifths :
    ∃ C : ℝ, 0 < C ∧ ∀ᶠ n : ℕ in atTop, C * (n : ℝ) ^ (-(22 / 25 : ℝ)) ≤ R n := by
  obtain ⟨C, hC, h⟩ := nested_radius 3 (by decide)
  refine ⟨C, hC, ?_⟩
  filter_upwards [h, eventually_ge_atTop 1] with n hn hn1
  exact (mul_le_mul_of_nonneg_left (Real.rpow_le_rpow_of_exponent_le
    (by exact_mod_cast hn1) (by linarith [three_level_exponent])) hC.le).trans hn

end CylinderPacking.Asymptotic.Multiscale
