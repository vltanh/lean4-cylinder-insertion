import CylinderPacking.Asymptotic
import CylinderPacking.Iteration

/-!
Uncompiled draft of the nested construction. Level 0 below is level 1 in the
paper. The admitted estimates are named separately. The separation and
interpolation arguments use their stated conclusions.
-/

noncomputable section
open Filter
open scoped BigOperators
namespace CylinderPacking.Asymptotic.Multiscale
open CylinderInsertion.CubeDigits
open CylinderPacking.Asymptotic

def order (k : ℕ) : ℕ → ℕ
  | 0 => k
  | l+1 => 5*order k l+1

def previous (k : ℕ) : ℕ → ℕ
  | 0 => 0
  | l+1 => order k l

def highDigits (m p : ℕ) := 21*(m-p)-1-12*m

/-- At level m the low 12m base-91 digits are encoded by 4m restricted
radix-91³ digits; the remaining high digits are unrestricted. -/
abbrev Block (m p : ℕ) :=
  Fin (91^(4*m)) × Word91 (4*m) × Fin (91^(highDigits m p))

def whole {m p : ℕ} (a : Block m p) : Label m :=
  (a.1, a.2.1, ⟨a.2.2.val, by
    apply lt_of_lt_of_le a.2.2.isLt
    apply Nat.pow_le_pow_right (by decide)
    unfold highDigits
    omega⟩)

theorem whole_inj {m p : ℕ} : Function.Injective (@whole m p) := by
  rintro ⟨i,w,a⟩ ⟨j,z,b'⟩ h
  have hi := congrArg Prod.fst h
  have hw := congrArg (fun v : Label m => v.2.1) h
  have hz := congrArg (fun v : Label m => v.2.2.val) h
  exact Prod.ext hi (Prod.ext hw (Fin.ext hz))

abbrev Code (L k : ℕ) := (l : Fin L) → Block (order k l.val) (previous k l.val)

def stepX {L k : ℕ} (κ : ℝ) (a : Code L k) (l : Fin L) :=
  lon κ (whole (a l))

def stepY {L k : ℕ} (κ : ℝ) (a : Code L k) (l : Fin L) :=
  (heightIndex (whole (a l)) : ℝ) * pitch κ (order k l.val)

def sumX {L k : ℕ} (κ : ℝ) (a : Code L k) := ∑ l, stepX κ a l
def sumY {L k : ℕ} (κ : ℝ) (a : Code L k) := ∑ l, stepY κ a l
def tau {L k : ℕ} (κ : ℝ) (a : Code L k) :=
  Real.pi/2 + c*sumX κ a + sumY κ a

def tail {L : ℕ} (f : Fin L → ℝ) (l : Fin L) :=
  ∑ t, if l < t then f t else 0

def g (t : ℝ) := phase t-c*t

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
  have ht (t : Fin L) : f t = (if t=l then f l else 0) +
      (if l<t then f t else 0) := by
    rcases lt_trichotomy t l with h|h|h
    · simp [h.ne, not_lt.mpr h.le, hz t h]
    · simp [h]
    · simp [h.ne', h]
  calc
    (∑ t, f t) = ∑ t, ((if t=l then f l else 0) + (if l<t then f t else 0)) :=
      Finset.sum_congr rfl (fun t _ => ht t)
    _ = _ := by simp [tail, Finset.sum_add_distrib]

/-- Reverse triangle inequality at the first differing block. -/
theorem stable_first {γ h v ξ ζ : ℝ} (hγ : 0 ≤ γ)
    (head : 3*γ/4 ≤ |v-g h|)
    (heightTail : |ζ| ≤ 2*γ/91)
    (phaseTail : |g (h+ξ)-g h| ≤ 32*γ/(91:ℝ)^3) :
    γ/2 ≤ |(v+ζ)-g (h+ξ)| := by
  have h₁ : |v-g h| ≤ |(v+ζ)-g (h+ξ)| + |g (h+ξ)-g h| + |ζ| := by
    calc
      |v-g h| = |((v+ζ)-g (h+ξ) + (g (h+ξ)-g h)) + (-ζ)| := by congr 1 <;> ring
      _ ≤ |(v+ζ)-g (h+ξ) + (g (h+ξ)-g h)| + |-ζ| := abs_add_le _ _
      _ ≤ _ := by rw [abs_neg]; linarith [abs_add_le ((v+ζ)-g (h+ξ)) (g (h+ξ)-g h)]
  norm_num at phaseTail
  linarith

/-- The one-level nonzero integer and Taylor remainder give the discrepancy
at the head block. This is reused with smaller high-digit ranges. -/
theorem head_gap {L k : ℕ} {κ K : ℝ} (hκ : 0 < κ)
    (a b' : Code L k) (l : Fin L) (hne : a l ≠ b' l)
    (hTaylor : ∀ x : ℝ, |x| ≤ 1/4 → |phase x-c*x-b*x^3| ≤ K*|x|^7)
    (hh : |stepX κ a l-stepX κ b' l| ≤ 1/4)
    (budget : K*|stepX κ a l-stepX κ b' l|^7 ≤ pitch κ (order k l.val)/4) :
    3*pitch κ (order k l.val)/4 ≤
      |(stepY κ a l-stepY κ b' l)-g (stepX κ a l-stepX κ b' l)| := by
  let x := stepX κ a l-stepX κ b' l
  let y := stepY κ a l-stepY κ b' l
  have h := phase_mismatch hκ (whole (a l)) (whole (b' l))
    (fun he => hne (whole_inj he))
  have h₁ : pitch κ (order k l.val) ≤ |y-b*x^3| := by
    convert h using 1 <;> simp only [angle, x, y, stepX, stepY] <;> ring_nf
  have h₂ : |g x-b*x^3| ≤ pitch κ (order k l.val)/4 := (hTaylor x hh).trans budget
  have h₃ : |y-b*x^3| ≤ |y-g x|+|g x-b*x^3| := by
    convert abs_add_le (y-g x) (g x-b*x^3) using 1 <;> ring
  change 3*pitch κ (order k l.val)/4 ≤ |y-g x|
  linarith

/-- The analytic and geometric-series bounds, uniform in the number of
levels. For aperture X_l = κ/91^(3k_l), the horizontal tail is ≤2X_(l+1)
and the reduced height tail ≤2γ_l/91. Locally |g'(x)|≤4b|x|²; the MVT
bounds phase variation by 32b X_l² X_(l+1) = 32γ_l/91³. The last level
has zero tails. This is a remaining Lean port. -/
theorem mesh_and_tails (K : ℝ) (hK : 0<K) :
    ∃ κ : ℝ, 0<κ ∧ ∀ L k : ℕ, 0<k → ∀ a b' : Code L k,
      |sumX κ a-sumX κ b'| ≤ 1/4 ∧ |tau κ a-Real.pi/2| ≤ 1/4 ∧
      ∀ l : Fin L,
        let X := fun t => stepX κ a t-stepX κ b' t
        let Y := fun t => stepY κ a t-stepY κ b' t
        let γ := pitch κ (order k l.val)
        |X l| ≤ 1/4 ∧ K*|X l|^7 ≤ γ/4 ∧ |tail Y l| ≤ 2*γ/91 ∧
        |g (X l+tail X l)-g (X l)| ≤ 32*γ/(91:ℝ)^3 := by
  sorry

private theorem order_mono (k : ℕ) : Monotone (order k) := by
  apply monotone_nat_of_le_succ
  intro n
  simp only [order]
  omega

private theorem pitch_anti {κ : ℝ} (hκ : 0<κ) {k j : ℕ} (h : k≤j) :
    pitch κ j ≤ pitch κ k := by
  have hpow : (91:ℝ)^(7*k) ≤ (91:ℝ)^(7*j) :=
    pow_le_pow_right₀ (by norm_num) (by omega)
  have hm : mesh κ j ≤ mesh κ k :=
    div_le_div_of_nonneg_left hκ.le (by positivity) hpow
  unfold pitch
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by unfold mesh; positivity) hm 3) b_pos.le

theorem nested_levels :
    ∃ κ : ℝ, 0<κ ∧ ∀ L k : ℕ, 0<L → 0<k →
      HasClearance (Fintype.card (Code L k)) (pitch κ (order k (L-1))/8) := by
  classical
  obtain ⟨K,hK,hTaylor⟩ := phase_remainder
  obtain ⟨κ,hκ,est⟩ := mesh_and_tails K hK
  refine ⟨κ,hκ,?_⟩
  intro L k hL hk
  let e := (Fintype.equivFin (Code L k)).symm
  refine ⟨fun i => flag (sumX κ (e i)) (tau κ (e i)), fun _ => flag_tangent _ _, ?_⟩
  intro i j hij
  let a := e i
  let b' := e j
  obtain ⟨l,hd,earlier⟩ := first_difference (a:=a) (b':=b') (fun eq => hij (e.injective eq))
  let X := fun t => stepX κ a t-stepX κ b' t
  let Y := fun t => stepY κ a t-stepY κ b' t
  have sx : sumX κ a-sumX κ b'=X l+tail X l := by
    unfold sumX
    rw [← Finset.sum_sub_distrib]
    apply sum_from_first
    intro t ht
    simp [X,stepX,earlier t ht]
  have sy : sumY κ a-sumY κ b'=Y l+tail Y l := by
    unfold sumY
    rw [← Finset.sum_sub_distrib]
    apply sum_from_first
    intro t ht
    simp [Y,stepY,earlier t ht]
  obtain ⟨hwindow,ha,allEst⟩ := est L k hk a b'
  obtain ⟨hx,hbudget,hyTail,hgTail⟩ := allEst l
  have hγ : 0 ≤ pitch κ (order k l.val) := by unfold pitch mesh; have := b_pos; positivity
  have hstable := stable_first hγ (head_gap hκ a b' l hd hTaylor hx hbudget) hyTail hgTail
  have hs : pitch κ (order k l.val)/2 ≤ |(sumY κ a-sumY κ b')-g (sumX κ a-sumX κ b')| := by
    rw [sx,sy]; exact hstable
  have hlast := pitch_anti hκ (order_mono k (show l.val ≤ L-1 by omega))
  have hD : pitch κ (order k (L-1))/8 ≤ |(tau κ a-tau κ b')-phase (sumX κ a-sumX κ b')|/4 := by
    have he : (tau κ a-tau κ b')-phase (sumX κ a-sumX κ b') =
        (sumY κ a-sumY κ b')-g (sumX κ a-sumX κ b') := by unfold tau g; ring
    rw [he]; linarith
  have hpr := flag_projection _ _ _ _ hwindow ha (est L k hk b' a).2.1
  intro t u
  exact (pow_le_pow_left₀ (by unfold pitch mesh; have := b_pos; positivity) hD 2).trans (hpr t u)

def slopeSum (L : ℕ) := ∑ l ∈ Finset.range L, 5^l
def growth (L : ℕ) : ℕ := 91^(21*5^(L-1)) * 14^(4*slopeSum L)
def decay (L : ℕ) : ℕ := 91^(21*5^(L-1))
def beta : ℝ := Real.log 14/Real.log 91
def exponent (L : ℕ) : ℝ := 21/(21 + 5*beta*(1-(1/5:ℝ)^L))
def endpoint : ℝ := 21/(21 + 5*beta)

private def width91 (k l : ℕ) : ℕ :=
  12*order k l + highDigits (order k l) (previous k l)

private theorem block_card_raw (m p : ℕ) :
    Fintype.card (Block m p) = 91^(12*m+highDigits m p) * 14^(4*m) := by
  classical
  simp only [Block, Fintype.card_prod, Fintype.card_fin, word91_card, mul_pow, ←pow_mul]
  rw [show 12*m + highDigits m p = (4*m+2*(4*m)) + highDigits m p by omega]
  rw [pow_add, pow_add]
  ring

/-- This spelling of the exponent identity keeps natural subtraction out
of the telescope; it also checks that the requested high range exists. -/
private theorem width91_budget (k l : ℕ) (hk : 0<k) :
    width91 k l + 1 + 21*previous k l = 21*order k l := by
  cases l with
  | zero =>
    simp only [width91, highDigits, order, previous]
    omega
  | succ l =>
    simp only [width91, highDigits, order, previous]
    omega

private theorem width91_sum (k t : ℕ) (hk : 0<k) :
    (∑ l ∈ Finset.range (t+1), width91 k l) + (t+1) = 21*order k t := by
  induction t with
  | zero =>
    simpa [previous] using width91_budget k 0 hk
  | succ t ih =>
    rw [Finset.sum_range_succ]
    have ht := width91_budget k (t+1) hk
    simp only [previous] at ht
    omega

private theorem block_product (L k : ℕ) :
    (∏ l ∈ Finset.range L, Fintype.card (Block (order k l) (previous k l))) =
      91^(∑ l ∈ Finset.range L, width91 k l) *
      14^(4*∑ l ∈ Finset.range L, order k l) := by
  induction L with
  | zero => simp
  | succ L ih =>
    rw [Finset.prod_range_succ, ih, block_card_raw]
    change _ * (91^(width91 k L) * 14^(4*order k L)) = _
    simp only [Finset.sum_range_succ, Nat.mul_add, pow_add]
    ring

/-- Exact cardinality of all block sequences. -/
theorem code_card (L k : ℕ) (hL : 0<L) (hk : 0<k) :
    Fintype.card (Code L k) = 91^(21*order k (L-1)-L) *
        14^(4*∑ l ∈ Finset.range L, order k l) := by
  classical
  have hsum : (∑ l ∈ Finset.range L, width91 k l) = 21*order k (L-1)-L := by
    cases L with
    | zero => omega
    | succ t =>
      have h := width91_sum k t hk
      simpa only [Nat.succ_sub_one] using (show
        (∑ l ∈ Finset.range (t+1), width91 k l) = 21*order k t-(t+1) by omega)
  calc
    Fintype.card (Code L k) =
        ∏ l : Fin L, Fintype.card (Block (order k l.val) (previous k l.val)) := by
          unfold Code
          rw [Fintype.card_pi]
    _ = ∏ l ∈ Finset.range L, Fintype.card (Block (order k l) (previous k l)) :=
        Fin.prod_univ_eq_prod_range _ _
    _ = _ := by rw [block_product, hsum]

private theorem order_step (k l : ℕ) : order (k+1) l = 5^l*k + order 1 l := by
  induction l with
  | zero => simp [order]
  | succ l ih => simp only [order,ih,pow_succ]; ring

private theorem order_one_large (l : ℕ) : l+1 ≤ order 1 l := by
  induction l with
  | zero => decide
  | succ l ih => simp only [order]; omega

private theorem pitch_eq (κ : ℝ) (j : ℕ) : pitch κ j = b*κ^3/(91:ℝ)^(21*j) := by
  simp only [pitch,mesh,div_pow,← pow_mul]
  rw [show 7*j*3=21*j by omega]
  ring

/-- Extract the two geometric bases from the exact count at k+1.
The identity order (k+1) l = 5^l*k + order 1 l gives both conclusions.
No geometric separation assertion is included in this arithmetic bridge. -/
theorem geometric_bases (L : ℕ) (hL : 0<L) {κ : ℝ} (hκ : 0<κ) :
    ∃ C : ℝ, 0<C ∧ ∀ k : ℕ,
      growth L^k ≤ Fintype.card (Code L (k+1)) ∧
      C/(decay L : ℝ)^k ≤ pitch κ (order (k+1) (L-1))/8 := by
  refine ⟨pitch κ (order 1 (L-1))/8, by unfold pitch mesh; have := b_pos; positivity, ?_⟩
  intro k
  constructor
  · rw [code_card L (k+1) hL (Nat.zero_lt_succ k)]
    have hsum : slopeSum L*k ≤ ∑ l ∈ Finset.range L, order (k+1) l := by
      unfold slopeSum
      rw [Finset.sum_mul]
      apply Finset.sum_le_sum
      intro l _
      rw [order_step]
      omega
    have hl := order_one_large (L-1)
    have hex : (21*5^(L-1))*k ≤ 21*order (k+1) (L-1)-L := by
      rw [order_step]
      simp only [Nat.mul_add, Nat.mul_assoc]
      omega
    simp only [growth,mul_pow,← pow_mul]
    exact Nat.mul_le_mul (Nat.pow_le_pow_right (by decide) hex)
      (Nat.pow_le_pow_right (by decide) (by nlinarith))
  · apply le_of_eq
    simp only [pitch_eq,decay,Nat.cast_pow,Nat.cast_ofNat,← pow_mul,order_step,Nat.mul_add,pow_add]
    rw [show 21*(5^(L-1)*k)=(21*5^(L-1))*k by ring]
    field_simp
    <;> ring

private theorem slope_identity (L : ℕ) : 4*slopeSum L + 1 = 5^L := by
  induction L with
  | zero => simp [slopeSum]
  | succ L ih =>
    simp only [slopeSum,Finset.sum_range_succ,pow_succ]
    unfold slopeSum at ih
    omega

/-- Expand logs of powers and use 4*slopeSum L = 5^L - 1. -/
theorem base_logs (L : ℕ) (hL : 0<L) :
    1 < growth L ∧ 1 < (decay L : ℝ) ∧
    Real.log (decay L : ℝ)/Real.log (growth L : ℝ)=exponent L := by
  cases L with
  | zero => omega
  | succ l =>
    have hd : 1 < decay (l+1) := by
      unfold decay
      exact one_lt_pow₀ (by decide) (by positivity)
    have ha : 1 < growth (l+1) := by
      unfold growth
      exact lt_of_lt_of_le hd (Nat.le_mul_of_pos_right _ (by positivity))
    refine ⟨ha, by exact_mod_cast hd, ?_⟩
    have hs : 4*(slopeSum (l+1):ℝ)+1=(5:ℝ)^l*5 := by
      exact_mod_cast ((slope_identity (l+1)).trans (pow_succ 5 l))
    have hf : (1/5:ℝ)^(l+1) = 1/((5:ℝ)^l*5) := by rw [div_pow,pow_succ]; simp
    have h91 : 0<Real.log 91 := Real.log_pos (by norm_num)
    have h14 : 0<Real.log 14 := Real.log_pos (by norm_num)
    have hden : 0 < 21*(5:ℝ)^l*Real.log 91 + 4*(slopeSum (l+1):ℝ)*Real.log 14 := by positivity
    simp only [decay,growth,exponent,beta,Nat.add_sub_cancel,Nat.cast_mul,Nat.cast_pow,
      Nat.cast_ofNat]
    rw [Real.log_mul (by positivity) (by positivity)]
    simp only [Real.log_pow, Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat,hf]
    have ht : 0 < (5:ℝ)^l := by positivity
    have h1 : 1 ≤ (5:ℝ)^l := one_le_pow₀ (by norm_num)
    have h2 : 0 ≤ 1-1/((5:ℝ)^l*5) := by
      apply sub_nonneg.mpr
      apply (div_le_iff₀ (by positivity)).2
      linarith
    have hu : 0 < 21+5*(Real.log 14/Real.log 91)*(1-1/((5:ℝ)^l*5)) := by positivity
    apply (div_eq_div_iff hden.ne' hu.ne').2
    field_simp [h91.ne',ht.ne']
    <;> nlinarith [congrArg (fun x : ℝ => x*(5:ℝ)^l*Real.log 14*Real.log 91) hs,
                   congrArg (fun x : ℝ => x*(5:ℝ)^l*Real.log 14) hs]

theorem nested_radius (L : ℕ) (hL : 0<L) :
    ∃ C : ℝ, 0<C ∧ ∀ᶠ n : ℕ in atTop,
      C*(n:ℝ)^(-(exponent L)) ≤ R n := by
  obtain ⟨κ,hκ,lev⟩ := nested_levels
  obtain ⟨C,hC,bases⟩ := geometric_bases L hL hκ
  obtain ⟨ha,hb,logs⟩ := base_logs L hL
  have hge := power_law_of_levels (A:=growth L) (B:=(decay L:ℝ)) ha hb
    ⟨C,hC,fun k => weaken (by positivity) (bases k).2
      (truncate (bases k).1 (lev L (k+1) hL (Nat.zero_lt_succ k)))⟩
  simpa only [logs] using hge

theorem all_exponents (q : ℝ) (hq : endpoint<q) :
    ∃ C : ℝ, 0<C ∧ ∀ᶠ n : ℕ in atTop, C*(n:ℝ)^(-q) ≤ R n := by
  have hb : 0<beta := div_pos (Real.log_pos (by norm_num)) (Real.log_pos (by norm_num))
  have hp : Tendsto (fun L : ℕ => (1/5:ℝ)^L) atTop (nhds 0) :=
    tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num) (by norm_num)
  have hd : (21:ℝ)+5*beta*(1-0)≠0 := by positivity
  have he : Tendsto exponent atTop (nhds endpoint) := by
    unfold exponent endpoint
    simpa using (tendsto_const_nhds.div
      (tendsto_const_nhds.add (tendsto_const_nhds.mul (tendsto_const_nhds.sub hp))) hd)
  obtain ⟨L, hlt, hpos⟩ := (((tendsto_order.1 he).2 q hq).and (eventually_gt_atTop 0)).exists
  obtain ⟨C,hC,h⟩ := nested_radius L hpos
  refine ⟨C,hC,?_⟩
  filter_upwards [h,eventually_ge_atTop 1] with n hn hn1
  apply le_trans _ hn
  apply mul_le_mul_of_nonneg_left _ hC.le
  exact Real.rpow_le_rpow_of_exponent_le (by exact_mod_cast hn1) (by linarith)

/-- Three levels already imply the simple rational exponent 22/25. -/
theorem three_level_exponent : exponent 3 < 22/25 := by
  have hpow : (91:ℝ)^7 < 14^12 := by norm_num
  have hl := Real.log_lt_log (by positivity) hpow
  rw [Real.log_pow,Real.log_pow] at hl
  have h91 : 0<Real.log 91 := Real.log_pos (by norm_num)
  have hb : 7/12 < beta := by
    unfold beta
    apply (lt_div_iff₀ h91).2
    norm_num at hl
    linarith
  unfold exponent
  norm_num
  rw [div_lt_div_iff₀ (by linarith : 0 < 21 + 5 * beta * (124/125)) (by norm_num)]
  linarith

theorem radius_twenty_two_twenty_fifths :
    ∃ C : ℝ, 0<C ∧ ∀ᶠ n : ℕ in atTop, C*(n:ℝ)^(-(22/25:ℝ)) ≤ R n := by
  obtain ⟨C,hC,h⟩ := nested_radius 3 (by decide)
  refine ⟨C,hC,?_⟩
  filter_upwards [h,eventually_ge_atTop 1] with n hn hn1
  exact (mul_le_mul_of_nonneg_left (Real.rpow_le_rpow_of_exponent_le
    (by exact_mod_cast hn1) (by linarith [three_level_exponent])) hC.le).trans hn

end CylinderPacking.Asymptotic.Multiscale
