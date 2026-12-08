module

public import CylinderPacking.Multiscale

/-! Backward digit schedules and the logarithmically corrected endpoint bound. -/
@[expose] public noncomputable section

open Filter
open scoped BigOperators
namespace CylinderPacking.Asymptotic.Multiscale

def endpointBase : ℝ := (91 : ℝ) ^ 21 * 14 ^ 5
def digitLoss : ℝ := Real.log ((91 : ℝ) * 14 ^ 5) / Real.log 5

/-- k₀ is at most 5; subsequent k's are 5 times the preceding scale plus
a gap between 1 and 5. The final scale is exactly m. -/
structure BackwardSchedule (m : ℕ) where
  L : ℕ
  hL : 0 < L
  k : Fin L → ℕ
  start_pos : 0 < k ⟨0, hL⟩
  start_le : k ⟨0, hL⟩ ≤ 5
  last_eq : k ⟨L - 1, by omega⟩ = m
  gap : ∀ (l : ℕ) (hl : l + 1 < L),
    5 * k ⟨l, by omega⟩ + 1 ≤ k ⟨l + 1, hl⟩ ∧ k ⟨l + 1, hl⟩ ≤ 5 * k ⟨l, by omega⟩ + 5

private def appendVal {m : ℕ} (s : BackwardSchedule m) (n : ℕ)
    (i : Fin (s.L + 1)) : ℕ := if hi : i.val < s.L then s.k ⟨i.val, hi⟩ else n

private def appendSchedule {m : ℕ} (s : BackwardSchedule m) (n : ℕ)
    (hlo : 5 * m + 1 ≤ n) (hhi : n ≤ 5 * m + 5) : BackwardSchedule n where
  L := s.L + 1
  hL := by omega
  k := appendVal s n
  start_pos := by simpa [appendVal, s.hL] using s.start_pos
  start_le := by simpa [appendVal, s.hL] using s.start_le
  last_eq := by simp [appendVal]
  gap := by
    intro l hl
    have hl0 : l < s.L := by omega
    by_cases hl1 : l + 1 < s.L
    · simpa [appendVal, hl0, hl1] using s.gap l hl1
    · have he : l = s.L - 1 := by omega
      have hk : s.k ⟨l, hl0⟩ = m :=
        (congrArg s.k (show (⟨l, hl0⟩ : Fin s.L) = ⟨s.L - 1, by have := s.hL; omega⟩ from
          Fin.ext he)).trans s.last_eq
      simpa [appendVal, hl0, hl1, hk] using And.intro hlo hhi

private theorem append_total {m n : ℕ} (s : BackwardSchedule m)
    (hlo : 5 * m + 1 ≤ n) (hhi : n ≤ 5 * m + 5) :
    (∑ l, (appendSchedule s n hlo hhi).k l) = (∑ l, s.k l) + n := by
  change (∑ l : Fin (s.L + 1), appendVal s n l) = _
  rw [Fin.sum_univ_castSucc]
  simp [appendVal]

private theorem schedule_exists (m : ℕ) (hm : 0 < m) :
    ∃ s : BackwardSchedule m, s.L ≤ m ∧ 5 ^ (s.L - 1) ≤ m ∧
      5 * m ≤ 4 * (∑ l, s.k l) + 5 * s.L := by
  induction m using Nat.strong_induction_on with
  | ind m ih =>
    by_cases small : m ≤ 5
    · let s : BackwardSchedule m := ⟨1, by decide, fun _ => m, hm, small, rfl, by
          intro l hl; omega⟩
      refine ⟨s, hm, ?_, ?_⟩
      · simpa [s] using Nat.succ_le_of_lt hm
      · simp [s]; omega
    · let p := (m - 1) / 5
      have hp : 0 < p := by dsimp [p]; omega
      have hpm : p < m := by dsimp [p]; omega
      have hlo : 5 * p + 1 ≤ m := by dsimp [p]; omega
      have hhi : m ≤ 5 * p + 5 := by dsimp [p]; omega
      obtain ⟨s, hsL, hpow, hsum⟩ := ih p hpm hp
      let t := appendSchedule s m hlo hhi
      have tls : t.L = s.L + 1 := rfl
      have htot : (∑ l, t.k l) = (∑ l, s.k l) + m := append_total s hlo hhi
      refine ⟨t, by omega, ?_, ?_⟩
      · have hpow' : 5 ^ s.L = 5 ^ (s.L - 1) * 5 := by
          rw [← pow_succ]
          have hs := s.hL
          congr 1; omega
        rw [tls, Nat.add_sub_cancel, hpow']
        omega
      · rw [htot, tls]
        omega

/-- Backward digit scales together with their sharp count estimate. -/
theorem schedules_with_count (m : ℕ) (hm : 0 < m) :
    ∃ s : BackwardSchedule m,
      (1 / ((91 : ℝ) * 14 ^ 5)) * endpointBase ^ m * (m : ℝ) ^ (-digitLoss) ≤
      ((91 ^ (21 * m - s.L) * 14 ^ (4*∑ l, s.k l) : ℕ) : ℝ) := by
  obtain ⟨s, hsL, hpow, hsum⟩ := schedule_exists m hm
  refine ⟨s, ?_⟩
  let G := (91 : ℝ) * 14 ^ 5
  have hmR : 0 < (m : ℝ) := by exact_mod_cast hm
  have hg : 0 < Real.log G := Real.log_pos (by norm_num [G])
  have h5 : 0 < Real.log 5 := Real.log_pos (by norm_num)
  have h14 : 0 < Real.log 14 := Real.log_pos (by norm_num)
  have hD : 0 < digitLoss := div_pos hg h5
  have hDq : digitLoss * Real.log 5 = Real.log G := by
    change Real.log G / Real.log 5 * Real.log 5 = _
    field_simp
  have hpowR : (5 : ℝ) ^ (s.L - 1) ≤ m := by exact_mod_cast hpow
  have hlen := Real.log_le_log (by positivity) hpowR
  rw [Real.log_pow, Nat.cast_sub (by have := s.hL; omega : 1 ≤ s.L), Nat.cast_one] at hlen
  have hls : (s.L : ℝ) * Real.log G ≤ Real.log G + digitLoss * Real.log (m : ℝ) := by
    nlinarith [mul_le_mul_of_nonneg_left hlen hD.le,
      congrArg (fun z : ℝ => (s.L : ℝ) * z) hDq]
  have hsumR : 5 * (m : ℝ) ≤ 4 * ((∑ l, s.k l : ℕ) : ℝ) + 5 * (s.L : ℝ) := by exact_mod_cast hsum
  have hG : Real.log G = Real.log 91 + 5 * Real.log 14 := by
    dsimp [G]
    rw [Real.log_mul (by norm_num) (by positivity), Real.log_pow]
    norm_num
  have hE : Real.log endpointBase = 21 * Real.log 91 + 5 * Real.log 14 := by
    unfold endpointBase
    rw [Real.log_mul (by positivity) (by positivity), Real.log_pow, Real.log_pow]
    norm_num
  have hGpos : 0 < G := by dsimp [G]; positivity
  have hEpos : 0 < endpointBase := by unfold endpointBase; positivity
  change (1 / G) * endpointBase ^ m * (m : ℝ) ^ (-digitLoss) ≤ _
  apply (Real.log_le_log_iff (by positivity) (by positivity)).mp
  push_cast
  rw [Real.log_mul
      (show (1 / G) * endpointBase ^ m ≠ 0 by positivity)
      (show (m : ℝ) ^ (-digitLoss) ≠ 0 by positivity),
    Real.log_mul (show (1 / G) ≠ 0 by positivity) (pow_ne_zero _ hEpos.ne'),
    Real.log_div (by norm_num) hGpos.ne', Real.log_one,
    Real.log_pow endpointBase, Real.log_rpow hmR,
    Real.log_mul (x := (91 : ℝ) ^ (21 * m - s.L)) (y := (14 : ℝ) ^ (4*∑ l, s.k l))
      (by positivity) (by positivity),
    Real.log_pow 91, Real.log_pow 14, Nat.cast_sub (by omega : s.L ≤ 21 * m)]
  push_cast
  rw [hG] at hls
  rw [hE, hG]
  push_cast at hsumR
  nlinarith [mul_le_mul_of_nonneg_right hsumR h14.le]

/-- Extend beyond the last index by the smallest allowable next scale. -/
private def extendScale {m : ℕ} (s : BackwardSchedule m) : ℕ → ℕ
  | 0 => s.k ⟨0, s.hL⟩
  | i + 1 => if hi : i + 1 < s.L then s.k ⟨i + 1, hi⟩ else 5 * extendScale s i + 1

private theorem extendScale_eq {m : ℕ} (s : BackwardSchedule m) {i : ℕ}
    (hi : i < s.L) : extendScale s i = s.k ⟨i, hi⟩ := by
  cases i with
  | zero => rfl
  | succ i => simp [extendScale, hi]

private def stageStream {m : ℕ} (s : BackwardSchedule m) : Stream where
  stage := extendScale s
  gap := by
    intro i
    by_cases hi : i + 1 < s.L
    · rw [extendScale_eq s hi, extendScale_eq s (show i < s.L by omega)]
      exact (s.gap i hi).1
    · simp [extendScale, hi]

/-- Packings from backward schedules have a clearance coefficient uniform in the final scale. -/
theorem schedule_packings :
    ∃ C : ℝ, 0 < C ∧ ∀ m : ℕ, 0 < m → ∀ s : BackwardSchedule m,
      HasClearance (91 ^ (21 * m - s.L) * 14 ^ (4*∑ l, s.k l)) (C / (91 : ℝ) ^ (21 * m)) := by
  obtain ⟨κ, hκ, pack⟩ := Variable.nested_levels
  refine ⟨b * κ ^ 3 / 8, by have := b_pos; positivity, ?_⟩
  intro m _ s
  let r := stageStream s
  have hstart : 0 < Variable.order r 0 := s.start_pos
  have hlast : Variable.order r (s.L - 1) = m :=
    (extendScale_eq s (show s.L - 1 < s.L by have := s.hL; omega)).trans s.last_eq
  have hsum : (∑ l ∈ Finset.range s.L, Variable.order r l)=∑ i, s.k i := by
    calc
      _ = ∑ i : Fin s.L, Variable.order r i.val := (Fin.sum_univ_eq_sum_range _ _).symm
      _ = _ := Finset.sum_congr rfl (fun i _ => extendScale_eq s i.isLt)
  have hcard := Variable.code_card s.L r s.hL hstart
  rw [hlast, hsum] at hcard
  have hpack := pack s.L r s.hL hstart
  rw [hcard, hlast] at hpack
  have hd : pitch κ m / 8 = (b * κ ^ 3 / 8) / (91 : ℝ) ^ (21 * m) := by
    simp only [pitch, mesh, div_pow, ← pow_mul]
    rw [show 7 * m * 3 = 21 * m by omega]
    ring
  rwa [hd] at hpack

theorem log_corrected_levels :
    ∃ C : ℝ, 0 < C ∧ ∀ m : ℕ, 0 < m → ∃ N : ℕ,
      (1 / ((91 : ℝ) * 14 ^ 5)) * endpointBase ^ m * (m : ℝ) ^ (-digitLoss) ≤ (N : ℝ) ∧
      HasClearance N (C / (91 : ℝ) ^ (21 * m)) := by
  obtain ⟨C, hC, pack⟩ := schedule_packings
  refine ⟨C, hC, ?_⟩
  intro m hm
  obtain ⟨s, card⟩ := schedules_with_count m hm
  exact ⟨_, card, pack m hm s⟩

/-- The ceiling of (log n + D log(log n) + S)/log E is at most H log n
for large n. The constant S pays for the factor H^D in the level count. -/
theorem log_corrected_inverse :
    ∃ A : ℝ, 0 < A ∧ ∀ᶠ n : ℕ in atTop, ∃ m : ℕ, 0 < m ∧
      (n : ℝ) ≤ (1 / ((91 : ℝ) * 14 ^ 5)) * endpointBase ^ m * (m : ℝ) ^ (-digitLoss) ∧
      A * (n : ℝ) ^ (-endpoint) * (Real.log (n : ℝ)) ^ (-(digitLoss * endpoint)) ≤
        1 / (91 : ℝ) ^ (21 * m) := by
  let E := endpointBase
  let G := (91 : ℝ) * 14 ^ 5
  let D := digitLoss
  let q := endpoint
  have hE : 1 < E := by norm_num [E, endpointBase]
  have he : 0 < Real.log E := Real.log_pos hE
  have hG : 1 < G := by norm_num [G]
  have hg : 0 < Real.log G := Real.log_pos hG
  have hD : 0 < D := div_pos hg (Real.log_pos (by norm_num))
  have h91 : 0 < Real.log 91 := Real.log_pos (by norm_num)
  have h14 : 0 < Real.log 14 := Real.log_pos (by norm_num)
  have hq : 0 < q := by dsimp [q, endpoint, beta]; positivity
  have hqe : q * Real.log E = 21 * Real.log 91 := by
    unfold q endpoint beta E endpointBase
    rw [Real.log_mul (by positivity) (by positivity), Real.log_pow, Real.log_pow]
    norm_num
    field_simp
  let H := (2 + D) / Real.log E + 1
  have hH : 1 < H := by dsimp [H]; linarith [div_pos (by linarith : 0 < 2 + D) he]
  let S := Real.log G + D * Real.log H
  have hS : 0 < S := add_pos hg (mul_pos hD (Real.log_pos hH))
  refine ⟨Real.exp (-q * (S + Real.log E)), Real.exp_pos _, ?_⟩
  have hlim : Tendsto (fun n : ℕ => Real.log (n : ℝ)) atTop atTop :=
    Real.tendsto_log_atTop.comp tendsto_natCast_atTop_atTop
  filter_upwards [(tendsto_atTop.1 hlim) (max 1 S), eventually_gt_atTop 0] with n hn hn0
  let x := Real.log (n : ℝ)
  have hx : 1 ≤ x := (le_max_left _ _).trans hn
  have hx0 : 0 < x := lt_of_lt_of_le zero_lt_one hx
  have hsx : S ≤ x := (le_max_right _ _).trans hn
  have hxn : 0 < (n : ℝ) := by exact_mod_cast hn0
  have hlogx : 0 ≤ Real.log x := Real.log_nonneg hx
  let z := (x + D * Real.log x + S) / Real.log E
  have hz : 0 < z := by dsimp [z]; positivity
  let m : ℕ := ⌈z⌉₊
  have hlow : z ≤ (m : ℝ) := Nat.le_ceil z
  have hupp : (m : ℝ) < z + 1 := Nat.ceil_lt_add_one hz.le
  have hm : 0 < m := by exact_mod_cast (lt_of_lt_of_le hz hlow)
  have hmR : 0 < (m : ℝ) := by exact_mod_cast hm
  have lower : x + D * Real.log x + S ≤ (m : ℝ) * Real.log E := (div_le_iff₀ he).1 hlow
  have upper : (m : ℝ) * Real.log E ≤ x + D * Real.log x + S + Real.log E := by
    have ht : (m : ℝ) - 1 < z := by linarith
    have ht' := (lt_div_iff₀ he).1 ht
    linarith
  have hmH : (m : ℝ) ≤ H * x := by
    have hz' : z ≤ ((2 + D) * x) / Real.log E := by
      apply (div_le_div_iff_of_pos_right he).2
      nlinarith [mul_le_mul_of_nonneg_left (Real.log_le_self hx0.le) hD.le]
    calc
      (m : ℝ) ≤ z + 1 := hupp.le
      _ ≤ ((2 + D) * x) / Real.log E + x := by linarith
      _ = H * x := by dsimp [H]; ring
  have hlogm := Real.log_le_log hmR hmH
  rw [Real.log_mul (by linarith : H ≠ 0) hx0.ne'] at hlogm
  refine ⟨m, hm, ?_, ?_⟩
  · change (n : ℝ) ≤ (1 / G) * E ^ m * (m : ℝ) ^ (-D)
    apply (Real.log_le_log_iff hxn (by positivity)).mp
    rw [Real.log_mul (by positivity) (by positivity), Real.log_mul (by positivity) (by positivity),
      Real.log_div (by norm_num) (by linarith : G ≠ 0), Real.log_one, Real.log_pow, Real.log_rpow hmR]
    change x ≤ _
    dsimp [S] at lower
    nlinarith [mul_le_mul_of_nonneg_left hlogm hD.le]
  · change Real.exp (-q * (S + Real.log E)) * (n : ℝ) ^ (-q) * x ^ (-(D * q)) ≤ 1 / (91 : ℝ) ^ (21 * m)
    apply (Real.log_le_log_iff (by positivity) (by positivity)).mp
    rw [Real.log_mul (by positivity) (by positivity), Real.log_mul (by positivity) (by positivity),
      Real.log_exp, Real.log_rpow hxn, Real.log_rpow hx0, Real.log_div (by norm_num) (by positivity),
      Real.log_one, Real.log_pow]
    push_cast
    change -q * (S + Real.log E) + -q * x + -(D * q) * Real.log x ≤ 0 - (21 * (m : ℝ)) * Real.log 91
    nlinarith [mul_le_mul_of_nonneg_left upper hq.le,
      congrArg (fun t : ℝ => (m : ℝ) * t) hqe]

theorem radius_endpoint_with_log :
    ∃ a : ℝ, 0 < a ∧ ∀ᶠ n : ℕ in atTop,
      a * (n : ℝ) ^ (-endpoint) * (Real.log (n : ℝ)) ^ (-(digitLoss * endpoint)) ≤ R n := by
  obtain ⟨C, hC, levels⟩ := log_corrected_levels
  obtain ⟨A, hA, invert⟩ := log_corrected_inverse
  refine ⟨C * A / 2, by positivity, ?_⟩
  filter_upwards [invert, eventually_ge_atTop 3] with n hn hn3
  obtain ⟨m, hm, hcount, hscale⟩ := hn
  obtain ⟨N, hN, hpack⟩ := levels m hm
  have hnN : n ≤ N := by exact_mod_cast (le_trans hcount hN)
  have hR := radius_ge_half_clearance hn3 (by positivity) (truncate hnN hpack)
  calc
    _ = (C / 2) * (A * (n : ℝ) ^ (-endpoint) * (Real.log (n : ℝ)) ^ (-(digitLoss * endpoint))) := by ring
    _ ≤ (C / 2) * (1 / (91 : ℝ) ^ (21 * m)) := mul_le_mul_of_nonneg_left hscale (by positivity)
    _ = (C / (91 : ℝ) ^ (21 * m)) / 2 := by ring
    _ ≤ R n := hR

end CylinderPacking.Asymptotic.Multiscale
