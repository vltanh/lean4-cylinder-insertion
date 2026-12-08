module

public import CylinderInsertion.QuaternionCharts
import Mathlib.Tactic

@[expose] public section

open scoped Matrix

namespace CylinderInsertion

/-- A direction pair above a cutoff can be chosen to maximize the absolute
direction dot product of a finite family. -/
theorem exists_maximum_direction_pair {n : ℕ} (frames : Fin n → TangentFrame) (cutoff : ℝ)
    (h : ∃ i j, i ≠ j ∧ cutoff < |(frames i).direction ⬝ᵥ (frames j).direction|) :
    ∃ i j, i ≠ j ∧ cutoff < |(frames i).direction ⬝ᵥ (frames j).direction| ∧
      ∀ k l, k ≠ l →
        |(frames k).direction ⬝ᵥ (frames l).direction| ≤ |(frames i).direction ⬝ᵥ (frames j).direction| := by
  classical
  let pairs : Finset (Fin n × Fin n) := Finset.univ.filter (fun p => p.1 ≠ p.2)
  let closeness (p : Fin n × Fin n) := |(frames p.1).direction ⬝ᵥ (frames p.2).direction|
  obtain ⟨i, j, hne, hclose⟩ := h
  have hmem : (i, j) ∈ pairs := by simp [pairs, hne]
  obtain ⟨pair, hpair, hmax⟩ := Finset.exists_max_image pairs closeness ⟨(i, j), hmem⟩
  refine ⟨pair.1, pair.2, (Finset.mem_filter.mp hpair).2, hclose.trans_le (hmax _ hmem), ?_⟩
  intro k l hkl
  exact hmax (k, l) (by simp [pairs, hkl])

private def diagonalAction (x z : ℝ) (v : Vec) : Vec :=
  ![x * v 0, v 1, z * v 2]

private def quatSigns (x z : ℝ) (q : RotQuat) : RotQuat :=
  ![q 0, z * q 1, (x * z) * q 2, x * q 3]

private theorem quat_signs_sq (x z : ℝ) (hx : x ^ 2 = 1) (hz : z ^ 2 = 1) (q : RotQuat) :
    quatSq (quatSigns x z q) = quatSq q := by
  simp [quatSq, quatSigns, mul_pow, hx, hz]

private theorem quat_signs_columns (x z : ℝ) (hx : x ^ 2 = 1) (hz : z ^ 2 = 1) (q : RotQuat) :
    quatAct (quatSigns x z q) refFoot = diagonalAction x z (quatAct q refFoot) ∧
    quatAct (quatSigns x z q) refDir = z • diagonalAction x z (quatAct q refDir) := by
  rw [show quatAct (quatSigns x z q) refFoot =
      fun i => quatActNum (quatSigns x z q) refFoot i / quatSq q by
    unfold quatAct
    rw [quat_signs_sq x z hx hz]]
  rw [show quatAct (quatSigns x z q) refDir =
      fun i => quatActNum (quatSigns x z q) refDir i / quatSq q by
    unfold quatAct
    rw [quat_signs_sq x z hx hz]]
  rcases sq_eq_one_iff.mp hx with rfl | rfl <;> rcases sq_eq_one_iff.mp hz with rfl | rfl <;>
    constructor <;> funext i <;> fin_cases i <;>
    simp [diagonalAction, quatSigns, quatAct, quatActNum, refFoot, refDir,
      quatFootNum, quatDirNum, mul_comm] <;> ring

private theorem diagonal_clearance (x z : ℝ) (hx : x ^ 2 = 1) (hz : z ^ 2 = 1)
    (p u r v : Vec) (s : ℝ) :
    ClearanceSq (diagonalAction x z p) (diagonalAction x z u)
      (diagonalAction x z r) (diagonalAction x z v) s ↔ ClearanceSq p u r v s := by
  have heq (a b : ℝ) :
      sqNorm (diagonalAction x z p - diagonalAction x z r +
        (a • diagonalAction x z u - b • diagonalAction x z v)) =
      sqNorm (p - r + (a • u - b • v)) := by
    simp [diagonalAction, sqNorm, dotProduct, Fin.sum_univ_three]
    calc
      _ = x ^ 2 * (p 0 - r 0 + (a * u 0 - b * v 0)) ^ 2 +
          (p 1 - r 1 + (a * u 1 - b * v 1)) ^ 2 +
          z ^ 2 * (p 2 - r 2 + (a * u 2 - b * v 2)) ^ 2 := by ring
      _ = _ := by rw [hx, hz]; ring
  simp only [ClearanceSq, heq]

private theorem diagonal_dot (x z : ℝ) (hx : x ^ 2 = 1) (hz : z ^ 2 = 1) (u v : Vec) :
    diagonalAction x z u ⬝ᵥ diagonalAction x z v = u ⬝ᵥ v := by
  simp [diagonalAction, dotProduct, Fin.sum_univ_three]
  calc
    _ = x ^ 2 * (u 0 * v 0) + u 1 * v 1 + z ^ 2 * (u 2 * v 2) := by ring
    _ = _ := by rw [hx, hz]; ring

private theorem clearanceSq_neg_both (p u r v : Vec) (s : ℝ) :
    ClearanceSq p (-u) r (-v) s ↔ ClearanceSq p u r v s := by
  constructor <;> intro h a b <;> simpa [smul_neg, neg_smul] using h (-a) (-b)

/-- Clearance expressed through the reference foot and direction of two quaternions. -/
def QuatClearanceSq (q r : RotQuat) (s : ℝ) : Prop :=
  ClearanceSq (quatAct q refFoot) (quatAct q refDir) (quatAct r refFoot) (quatAct r refDir) s

private theorem quat_signs_clearance (x z : ℝ) (hx : x ^ 2 = 1) (hz : z ^ 2 = 1)
    (q r : RotQuat) (s : ℝ) :
    QuatClearanceSq (quatSigns x z q) (quatSigns x z r) s ↔ QuatClearanceSq q r s := by
  obtain ⟨hqf, hqu⟩ := quat_signs_columns x z hx hz q
  obtain ⟨hrf, hru⟩ := quat_signs_columns x z hx hz r
  rw [QuatClearanceSq, hqf, hqu, hrf, hru]
  rcases sq_eq_one_iff.mp hz with h | h
  · rw [h, one_smul, one_smul]
    exact diagonal_clearance x 1 hx (by norm_num) _ _ _ _ _
  · rw [h, neg_one_smul, neg_one_smul, clearanceSq_neg_both]
    exact diagonal_clearance x (-1) hx (by norm_num) _ _ _ _ _

private theorem quat_smul_sq (c : ℝ) (hc : c ^ 2 = 1) (q : RotQuat) :
    quatSq (c • q) = quatSq q := by
  simp [quatSq, Pi.smul_apply, smul_eq_mul, mul_pow, hc]

private theorem quat_smul_rot (c : ℝ) (hc : c ^ 2 = 1) (q : RotQuat) (v : Vec) :
    quatAct (c • q) v = quatAct q v := by
  have hnum (a b : ℝ) : (c*a)*(c*b) = a*b := by nlinarith [congrArg (fun t => t*a*b) hc]
  funext i
  fin_cases i <;>
    simp [quatAct, quat_smul_sq c hc, quatActNum, quatTransverseNum, quatFootNum, quatDirNum,
      Pi.smul_apply, smul_eq_mul, mul_pow, hc, hnum]

private noncomputable def nonnegativeSign (a : ℝ) : ℝ := if a < 0 then -1 else 1

private theorem nonnegativeSign_sq (a : ℝ) : nonnegativeSign a ^ 2 = 1 := by
  unfold nonnegativeSign
  split <;> norm_num

private theorem nonnegativeSign_mul (a : ℝ) : 0 ≤ nonnegativeSign a * a := by
  unfold nonnegativeSign
  split <;> linarith

private theorem quat_has_nonnegative_signs (q : RotQuat) :
    ∃ (c x z : ℝ) (exchange : Bool), c ^ 2 = 1 ∧ x ^ 2 = 1 ∧ z ^ 2 = 1 ∧
      ∀ i, 0 ≤ (c • quatSigns x z (if exchange then quatConj q else q)) i := by
  let a := nonnegativeSign (q 0)
  let b := nonnegativeSign (q 1)
  let c := nonnegativeSign (q 2)
  let d := nonnegativeSign (q 3)
  let product := a*b*c*d
  have ha : a ^ 2 = 1 := nonnegativeSign_sq _
  have hb : b ^ 2 = 1 := nonnegativeSign_sq _
  have hc : c ^ 2 = 1 := nonnegativeSign_sq _
  have hd : d ^ 2 = 1 := nonnegativeSign_sq _
  have hproduct : product ^ 2 = 1 := by simp [product, mul_pow, ha, hb, hc, hd]
  let exchange := decide (product = -1)
  have himag (k : Fin 4) (hk : k ≠ 0) :
      (if exchange then quatConj q else q) k = product * q k := by
    rcases sq_eq_one_iff.mp hproduct with h | h <;> fin_cases k <;> norm_num [exchange, h, quatConj] at *
  have hreal : (if exchange then quatConj q else q) 0 = q 0 := by
    split <;> simp [quatConj]
  have hxb : a * (c*d) * product = b := by
    calc
      _ = a^2 * c^2 * d^2 * b := by dsimp [product]; ring
      _ = _ := by rw [ha, hc, hd]; ring
  have hxc : a * ((b*c)*(c*d)) * product = c := by
    calc
      _ = a^2 * b^2 * c^2 * d^2 * c := by dsimp [product]; ring
      _ = _ := by rw [ha, hb, hc, hd]; ring
  have hxd : a * (b*c) * product = d := by
    calc
      _ = a^2 * b^2 * c^2 * d := by dsimp [product]; ring
      _ = _ := by rw [ha, hb, hc]; ring
  refine ⟨a, b*c, c*d, exchange, ha, by simp [mul_pow, hb, hc],
    by simp [mul_pow, hc, hd], fun i => ?_⟩
  fin_cases i
  · change 0 ≤ a * (if exchange then quatConj q else q) 0
    rw [hreal]
    exact nonnegativeSign_mul _
  · change 0 ≤ a * ((c*d) * (if exchange then quatConj q else q) 1)
    rw [himag _ (by decide), ← mul_assoc, ← mul_assoc, hxb]
    exact nonnegativeSign_mul _
  · change 0 ≤ a * (((b*c)*(c*d)) * (if exchange then quatConj q else q) 2)
    rw [himag _ (by decide), ← mul_assoc, ← mul_assoc, hxc]
    exact nonnegativeSign_mul _
  · change 0 ≤ a * ((b*c) * (if exchange then quatConj q else q) 3)
    rw [himag _ (by decide), ← mul_assoc, ← mul_assoc, hxd]
    exact nonnegativeSign_mul _

/-- An anchor and its close pivot can be exchanged and transformed so that the
pivot quaternion has nonnegative coordinates. Every pairwise clearance is
preserved, as is the pivot's direction dot product with the anchor. -/
theorem exists_canonical_anchored_pivot {ι : Type*} (g : ι → RotQuat)
    (hg : ∀ k, g k ≠ 0) (i j : ι) (hi : g i = ![1, 0, 0, 0]) (cutoff : ℝ)
    (hclose : cutoff * quatSq (g j) < quatDirNum (g j) 2) :
    ∃ (f : ι → RotQuat) (anchor pivot : ι),
      ((anchor = i ∧ pivot = j) ∨ (anchor = j ∧ pivot = i)) ∧
      (∀ k, f k ≠ 0) ∧
      quatAct (f anchor) refFoot = refFoot ∧ quatAct (f anchor) refDir = refDir ∧
      (∀ m, 0 ≤ f pivot m) ∧ cutoff * quatSq (f pivot) < quatDirNum (f pivot) 2 ∧
      (∀ k l, quatAct (f k) refDir ⬝ᵥ quatAct (f l) refDir =
        quatAct (g k) refDir ⬝ᵥ quatAct (g l) refDir) ∧
      ∀ k l s, QuatClearanceSq (f k) (f l) s ↔ QuatClearanceSq (g k) (g l) s := by
  obtain ⟨c, x, z, exchange, hc, hx, hz, hsign⟩ := quat_has_nonnegative_signs (g j)
  let base (k : ι) := if exchange then quatMul (quatConj (g j)) (g k) else g k
  let anchor := if exchange then j else i
  let pivot := if exchange then i else j
  let f (k : ι) := c • quatSigns x z (base k)
  have hn (k : ι) : base k ≠ 0 := by
    cases exchange
    · exact hg k
    · exact quat_mul_ne_zero (quat_conj_ne_zero (hg j)) (hg k)
  have hbaseClears (k l : ι) (s : ℝ) :
      QuatClearanceSq (base k) (base l) s ↔ QuatClearanceSq (g k) (g l) s := by
    cases exchange
    · rfl
    · have hrot := quat_conj_ne_zero (hg j)
      simp [base, QuatClearanceSq, quat_act_mul hrot (hg k), quat_act_mul hrot (hg l),
        quat_act_clearance hrot]
  have ha : ∃ r : ℝ, r ≠ 0 ∧ base anchor = ![r, 0, 0, 0] := by
    cases exchange
    · exact ⟨1, one_ne_zero, hi⟩
    · refine ⟨quatSq (g j), (quat_sq_pos (hg j)).ne', ?_⟩
      change quatMul (quatConj (g j)) (g j) = _
      funext k
      fin_cases k <;> simp [quatMul, quatConj, quatSq] <;> ring
  have hp : base pivot = if exchange then quatConj (g j) else g j := by
    cases exchange
    · rfl
    · change quatMul (quatConj (g j)) (g i) = quatConj (g j)
      rw [hi]
      funext k
      fin_cases k <;> simp [quatMul]
  have hnorm (k : ι) : quatSq (f k) = quatSq (base k) := by
    rw [show f k = _ from rfl, quat_smul_sq c hc, quat_signs_sq x z hx hz]
  have hnonzero (k : ι) : f k ≠ 0 := by
    intro he
    have h := hnorm k
    rw [he] at h
    exact (quat_sq_pos (hn k)).ne' (by simpa [quatSq] using h.symm)
  have hanchored (v : Vec) : quatAct (f anchor) v = v := by
    obtain ⟨r, hr, he⟩ := ha
    have hfixed : quatSigns x z ![r, 0, 0, 0] = ![r, 0, 0, 0] := by
      funext k
      fin_cases k <;> simp [quatSigns]
    change quatAct (c • quatSigns x z (base anchor)) v = v
    rw [quat_smul_rot c hc, he, hfixed, quat_act_scalar r hr]
  have hheight : quatDirNum (f pivot) 2 = quatDirNum (g j) 2 := by
    change quatDirNum (c • quatSigns x z (base pivot)) 2 = _
    rw [hp]
    cases exchange <;>
      simp [quatSigns, quatDirNum, quatConj, Pi.smul_apply, smul_eq_mul, mul_pow, hc, hx, hz]
  have hsize : quatSq (f pivot) = quatSq (g j) := by
    rw [hnorm, hp]
    cases exchange <;> simp [quatSq, quatConj]
  refine ⟨f, anchor, pivot, ?_, hnonzero, hanchored refFoot, hanchored refDir, ?_, ?_, ?_, ?_⟩
  · cases exchange <;> simp [anchor, pivot]
  · intro k
    change 0 ≤ (c • quatSigns x z (base pivot)) k
    rw [hp]
    exact hsign k
  · rwa [hsize, hheight]
  · intro k l
    change quatAct (c • quatSigns x z (base k)) refDir ⬝ᵥ
      quatAct (c • quatSigns x z (base l)) refDir = _
    rw [quat_smul_rot c hc, quat_smul_rot c hc, (quat_signs_columns x z hx hz (base k)).2,
      (quat_signs_columns x z hx hz (base l)).2, smul_dotProduct, dotProduct_smul,
      diagonal_dot x z hx hz]
    simp only [smul_eq_mul]
    rw [← mul_assoc, ← sq, hz, one_mul]
    cases exchange
    · rfl
    · have ht := quat_conj_ne_zero (hg j)
      simp [base, quat_act_mul ht (hg k), quat_act_mul ht (hg l), quat_act_dot ht]
  · intro k l s
    have hscale (q r : RotQuat) :
        QuatClearanceSq (c • q) (c • r) s ↔ QuatClearanceSq q r s := by
      simp only [QuatClearanceSq, quat_smul_rot c hc]
    change QuatClearanceSq (c • quatSigns x z (base k)) (c • quatSigns x z (base l)) s ↔ _
    exact (hscale _ _).trans ((quat_signs_clearance x z hx hz _ _ s).trans (hbaseClears k l s))

/-- For an oriented close pivot, a maximal quaternion coordinate can be
chosen as the scalar coordinate or the last imaginary coordinate. -/
theorem nonnegative_close_pivot_has_chart (q : RotQuat) (hn : ∀ k, 0 ≤ q k)
    (hclose : quatSq q < 3 * quatDirNum q 2) :
    ∃ k : Fin 4, (k = 0 ∨ k = 3) ∧ 0 < q k ∧ InQuaternionChart k (fun l => q l / q k) := by
  have hs : 2 * (q 1 ^ 2 + q 2 ^ 2) < q 0 ^ 2 + q 3 ^ 2 := by
    simp [quatSq, quatDirNum] at hclose
    linarith
  let k : Fin 4 := if q 0 ≤ q 3 then 3 else 0
  have hk : k = 0 ∨ k = 3 := by dsimp [k]; split <;> simp
  have h0 : q 0 ≤ q k := by dsimp [k]; split <;> simp_all
  have h3 : q 3 ≤ q k := by dsimp [k]; split <;> simp_all [le_of_lt]
  have hd : q 1 ^ 2 + q 2 ^ 2 < q k ^ 2 := by
    linarith [(sq_le_sq₀ (hn 0) (hn k)).mpr h0, (sq_le_sq₀ (hn 3) (hn k)).mpr h3]
  have hpos : 0 < q k := by
    apply lt_of_le_of_ne (hn k)
    intro h
    rw [← h] at hd
    nlinarith [sq_nonneg (q 1), sq_nonneg (q 2)]
  refine ⟨k, hk, hpos, div_self hpos.ne', fun l => ?_⟩
  rw [abs_div, abs_of_nonneg (hn l), abs_of_nonneg (hn k)]
  apply (div_le_one hpos).mpr
  fin_cases l
  · exact h0
  · exact (sq_lt_sq₀ (hn 1) (hn k)).mp (by linarith [sq_nonneg (q 2)]) |>.le
  · exact (sq_lt_sq₀ (hn 2) (hn k)).mp (by linarith [sq_nonneg (q 1)]) |>.le
  · exact h3

/-- Reversing an axis gives the chart 1 representative of a nonnegative
quaternion in chart 3. The positive scale convention fixes its remaining signs. -/
theorem nonnegative_pivot_reverse_chart {q : RotQuat}
    (hchart : InQuaternionChart 3 q) (hn : ∀ k, 0 ≤ q k) :
    let r := -quatReverse q
    InQuaternionChart 1 r ∧ 0 ≤ r 0 ∧ r 2 ≤ 0 ∧ r 3 ≤ 0 := by
  change InQuaternionChart 1 (-quatReverse q) ∧ 0 ≤ (-quatReverse q) 0 ∧
    (-quatReverse q) 2 ≤ 0 ∧ (-quatReverse q) 3 ≤ 0
  refine ⟨⟨?_, fun k => ?_⟩, ?_, ?_, ?_⟩
  · simpa [quatReverse] using hchart.1
  · fin_cases k <;> simp [quatReverse, hchart.2]
  · simpa [quatReverse] using hn 2
  · simpa [quatReverse] using hn 0
  · simpa [quatReverse] using hn 1

end CylinderInsertion
