module

public import CylinderPacking.Asymptotic

/-! Interpolation of geometric packing counts and clearances. -/

@[expose] public noncomputable section

open Filter
namespace CylinderPacking.Asymptotic

/-- Interpolating with the next level loses at most one factor B in clearance.
Here A is the count base and B is the reciprocal-clearance base. -/
theorem interpolate_levels {A : ℕ} {B C : ℝ} (hA : 1 < A) (hB : 1 < B)
    (hC : 0 < C) (levels : ∀ k : ℕ, HasClearance (A ^ k) (C / B ^ k))
    {n : ℕ} (hn : 3 ≤ n) :
    C / (2 * B) * (n : ℝ) ^ (-(Real.log B / Real.log (A : ℝ))) ≤ R n := by
  let q := Real.log B / Real.log (A : ℝ)
  let k := Nat.log A n
  have hA' : (1 : ℝ) < A := by exact_mod_cast hA
  have hA₀ : (0 : ℝ) < A := by linarith
  have hB₀ : 0 < B := by linarith
  have hn₀ : 0 < n := by omega
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn₀
  have hlogA := Real.log_pos hA'
  have hq : 0 < q := div_pos (Real.log_pos hB) hlogA
  have hlog : Real.log (A : ℝ) * q = Real.log B := by
    dsimp [q]
    field_simp [ne_of_gt hlogA]
  have hpow : ((A : ℝ) ^ k) ^ q = B ^ k := by
    calc
      ((A : ℝ) ^ k) ^ q = Real.exp (((k : ℝ) * Real.log (A : ℝ)) * q) := by
        rw [Real.rpow_def_of_pos (pow_pos hA₀ k), Real.log_pow]
      _ = Real.exp ((k : ℝ) * Real.log B) := by rw [mul_assoc, hlog]
      _ = B ^ k := by rw [← Real.log_pow, Real.exp_log (pow_pos hB₀ k)]
  have hlo : A ^ k ≤ n := Nat.pow_log_le_self A hn₀.ne'
  have hhi : n ≤ A ^ (k + 1) := (Nat.lt_pow_succ_log_self hA n).le
  have hreal : (A : ℝ) ^ k ≤ n := by exact_mod_cast hlo
  have hden : B ^ k ≤ (n : ℝ) ^ q := by
    rw [← hpow]
    exact Real.rpow_le_rpow (pow_nonneg hA₀.le k) hreal hq.le
  have inv_bound := one_div_le_one_div_of_le (pow_pos hB₀ k) hden
  have hrad := radius_ge_half_clearance hn
    (show 0 ≤ C / B ^ (k + 1) by positivity) (truncate hhi (levels (k + 1)))
  change C / (2 * B) * (n : ℝ) ^ (-q) ≤ R n
  calc
    _ = C / (2 * B) * (1 / (n : ℝ) ^ q) := by rw [Real.rpow_neg hn'.le, one_div]
    _ ≤ C / (2 * B) * (1 / B ^ k) :=
      mul_le_mul_of_nonneg_left inv_bound (by positivity)
    _ = (C / B ^ (k + 1)) / 2 := by
      rw [pow_succ]
      field_simp [hB₀.ne', (pow_pos hB₀ k).ne']
    _ ≤ R n := hrad

theorem power_law_of_levels {A : ℕ} {B : ℝ} (hA : 1 < A) (hB : 1 < B)
    (levelPack : ∃ C : ℝ, 0 < C ∧ ∀ k : ℕ, HasClearance (A ^ k) (C / B ^ k)) :
    ∃ c : ℝ, 0 < c ∧ ∀ᶠ n : ℕ in atTop,
      c * (n : ℝ) ^ (-(Real.log B / Real.log (A : ℝ))) ≤ R n := by
  obtain ⟨C, hC, levels⟩ := levelPack
  have hB₀ : 0 < B := by linarith
  refine ⟨C / (2 * B), by positivity, ?_⟩
  filter_upwards [eventually_ge_atTop (3 : ℕ)] with n hn
  exact interpolate_levels hA hB hC levels hn

/-- When the count grows faster than the reciprocal clearance,
the product of the number of cylinders and their common radius diverges. -/
theorem diverges_of_levels {A : ℕ} {B : ℝ} (hA : 1 < A) (hB : 1 < B)
    (hBA : B < (A : ℝ))
    (levelPack : ∃ C : ℝ, 0 < C ∧ ∀ k : ℕ, HasClearance (A ^ k) (C / B ^ k)) :
    Tendsto (fun n : ℕ => (n : ℝ) * R n) atTop atTop := by
  obtain ⟨c, hc, hbound⟩ := power_law_of_levels hA hB levelPack
  let q := Real.log B / Real.log (A : ℝ)
  have hA' : (1 : ℝ) < A := by exact_mod_cast hA
  have hB₀ : 0 < B := by linarith
  have hq : q < 1 := (div_lt_one (Real.log_pos hA')).2 (Real.log_lt_log hB₀ hBA)
  have grow : Tendsto (fun n : ℕ => (n : ℝ) ^ (1 - q)) atTop atTop :=
    (tendsto_rpow_atTop (sub_pos.mpr hq)).comp tendsto_natCast_atTop_atTop
  refine tendsto_atTop.2 fun t => ?_
  filter_upwards [tendsto_atTop.1 grow (t / c), hbound, eventually_ge_atTop (1 : ℕ)]
    with n ht hb hn
  have hn' : (0 : ℝ) < n := by exact_mod_cast (show 0 < n by omega)
  have hm := (div_le_iff₀ hc).1 ht
  calc
    t ≤ (n : ℝ) ^ (1 - q) * c := hm
    _ = (n : ℝ) * (c * (n : ℝ) ^ (-q)) := by
      rw [sub_eq_add_neg, Real.rpow_add hn', Real.rpow_one]
      ring
    _ ≤ (n : ℝ) * R n := mul_le_mul_of_nonneg_left hb hn'.le

/-- The concrete sequence of tangent-line packings answers Problem 13.3. -/
theorem problem_13_3 : Tendsto (fun n : ℕ => (n : ℝ) * R n) atTop atTop := by
  apply diverges_of_levels (A:=countBase) (B:=(decayBase : ℝ)) _ _ _ level_clearance
  · norm_num [countBase]
  · norm_num [decayBase]
  · norm_num [decayBase, countBase]

/-- The original logarithmic claim as a corollary of the concrete power law. -/
theorem log_lower_bound :
    ∃ C : ℝ, 0 < C ∧ ∀ᶠ n : ℕ in atTop, C * Real.log (n : ℝ) / (n : ℝ) ≤ R n := by
  let q := Real.log (decayBase : ℝ) / Real.log (countBase : ℝ)
  have hBA : (decayBase : ℝ) < (countBase : ℝ) := by norm_num [countBase, decayBase]
  have hB : 1 < (decayBase : ℝ) := by norm_num [decayBase]
  have hA : 1 < countBase := by norm_num [countBase]
  have hA' : (1 : ℝ) < countBase := by exact_mod_cast hA
  have hq : q < 1 := (div_lt_one (Real.log_pos hA')).2
    (Real.log_lt_log (by linarith) hBA)
  obtain ⟨C, hC, hr⟩ := power_law_of_levels hA hB level_clearance
  refine ⟨C * (1 - q), mul_pos hC (by linarith), ?_⟩
  filter_upwards [hr, eventually_ge_atTop (1 : ℕ)] with n h hn
  have hn' : (0 : ℝ) < n := by exact_mod_cast (show 0 < n by omega)
  have hp : 0 < (n : ℝ) ^ (1 - q) := Real.rpow_pos_of_pos hn' _
  have he := Real.log_le_sub_one_of_pos hp
  rw [Real.log_rpow hn'] at he
  apply le_trans _ h
  apply (div_le_iff₀ hn').2
  have hid : C * (n : ℝ) ^ (-q) * n = C * (n : ℝ) ^ (1 - q) := by
    rw [sub_eq_add_neg, Real.rpow_add hn', Real.rpow_one]
    ring
  rw [hid]
  nlinarith [mul_le_mul_of_nonneg_left he hC.le]

end CylinderPacking.Asymptotic
