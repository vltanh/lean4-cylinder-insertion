import Mathlib

/-! An uncompiled draft for the generic-direction reduction. The two inequalities
in `WeakPair` are the parallel-safe normalized line-distance test. The output
satisfies both inequalities strictly and has independent direction triples.
The parameter can be arbitrarily small and positive. -/

noncomputable section
open Filter Set
open scoped Topology BigOperators

namespace CylinderPacking.GenericPerturbation

abbrev V := ℝ × ℝ × ℝ
def dot (p q : V) := p.1*q.1 + p.2.1*q.2.1 + p.2.2*q.2.2
def scale (r : ℝ) (p : V) : V := (r*p.1, r*p.2.1, r*p.2.2)
def cross (p q : V) : V :=
  (p.2.1*q.2.2-p.2.2*q.2.1, p.2.2*q.1-p.1*q.2.2, p.1*q.2.1-p.2.1*q.1)
def det (u v w : V) := dot u (cross v w)
def sq (p : V) := dot p p

structure Axis where
  foot : V
  dir : V

def IsFrame (a : Axis) := sq a.foot = 1 ∧ sq a.dir = 1 ∧ dot a.foot a.dir = 0

def WeakPair (d : ℝ) (a b : Axis) : Prop :=
  d^2 ≤ sq (a.foot-b.foot) ∧
  d^2 * sq (cross a.dir b.dir) ≤ dot (a.foot-b.foot) (cross a.dir b.dir) ^ 2

def StrictPair (d : ℝ) (a b : Axis) : Prop :=
  d^2 < sq (a.foot-b.foot) ∧
  d^2 * sq (cross a.dir b.dir) < dot (a.foot-b.foot) (cross a.dir b.dir) ^ 2

def moment (i : ℕ) : V := (1, i, (i:ℝ)^2)
def twist (a : Axis) : V := cross a.foot a.dir
def raw (a : Axis) (i : ℕ) (t : ℝ) : V :=
  a.dir + scale t (twist a) + scale (t^2) (moment i)
def proj (p w : V) := scale (sq w) p - scale (dot p w) w
def normFactor (v : V) := (Real.sqrt (sq v))⁻¹
def normalized (v : V) := scale (normFactor v) v
def prefoot (a : Axis) (i : ℕ) (t : ℝ) := proj a.foot (raw a i t)
def curve (a : Axis) (i : ℕ) (t : ℝ) : Axis :=
  ⟨normalized (prefoot a i t), normalized (raw a i t)⟩

@[simp] private theorem sq_scale (t : ℝ) (v : V) :
    sq (scale t v)=t^2*sq v := by dsimp [sq,dot,scale]; ring
@[simp] private theorem dot_scale_left (t : ℝ) (v w : V) :
    dot (scale t v) w=t*dot v w := by dsimp [dot,scale]; ring
@[simp] private theorem dot_scale_right (t : ℝ) (v w : V) :
    dot v (scale t w)=t*dot v w := by dsimp [dot,scale]; ring
@[simp] private theorem cross_scale (r s : ℝ) (u v : V) :
    cross (scale r u) (scale s v)=scale (r*s) (cross u v) := by
  apply Prod.ext <;> try apply Prod.ext <;> dsimp [cross,scale] <;> ring
@[simp] private theorem scale_zero (v : V) : scale 0 v=0 := by simp [scale]
@[simp] private theorem scale_one (v : V) : scale 1 v=v := by rcases v with ⟨x,y,z⟩; simp [scale]
@[simp] private theorem raw_zero (a : Axis) (i : ℕ) : raw a i 0=a.dir := by simp [raw]
private theorem prefoot_zero {a : Axis} (ha : IsFrame a) (i : ℕ) :
    prefoot a i 0 = a.foot := by simp [prefoot,proj,ha.2.1,ha.2.2]
private theorem normalized_unit {v : V} (h : sq v=1) : normalized v=v := by
  simp [normalized,normFactor,h]
private theorem foot_zero (a : Axis) (i : ℕ) (ha : IsFrame a) :
    (curve a i 0).foot = a.foot := by
  change normalized (prefoot a i 0) = a.foot
  rw [prefoot_zero ha,normalized_unit ha.1]

private theorem normFactor_pos {v : V} (h : 0<sq v) : 0<normFactor v :=
  inv_pos.mpr (Real.sqrt_pos.2 h)

private theorem normalized_sq {v : V} (h : 0<sq v) : sq (normalized v)=1 := by
  have hs := Real.sq_sqrt h.le
  have hn := (Real.sqrt_pos.2 h).ne'
  simp only [normalized,sq_scale,normFactor,inv_pow]
  field_simp [hn] <;> nlinarith

private theorem proj_perp (v p : V) : dot (proj p v) v=0 := by
  dsimp [proj,scale,sq,dot]
  ring

private theorem raw_cont (a : Axis) (i : ℕ) : Continuous (raw a i) := by
  unfold raw scale; fun_prop
private theorem prefoot_cont (a : Axis) (i : ℕ) : Continuous (prefoot a i) := by
  unfold prefoot proj scale sq dot raw; fun_prop
private theorem foot_cont (a : Axis) (i : ℕ) (ha : IsFrame a) :
    ContinuousAt (fun t => (curve a i t).foot) 0 := by
  have hp := (prefoot_cont a i).continuousAt (x:=0)
  have hh : Real.sqrt (sq (prefoot a i 0)) ≠ 0 := by simp [prefoot_zero ha, ha.1]
  change ContinuousAt (fun t => scale (Real.sqrt (sq (prefoot a i t)))⁻¹ (prefoot a i t)) 0
  unfold scale sq dot at *
  fun_prop (disch := assumption)

private theorem regular (a : Axis) (i : ℕ) (ha : IsFrame a) :
    ∀ᶠ t : ℝ in 𝓝 0, 0<normFactor (raw a i t) ∧ IsFrame (curve a i t) := by
  have hp := (prefoot_cont a i).continuousAt (x:=0)
  have hv := (raw_cont a i).continuousAt (x:=0)
  have cp : ContinuousAt (fun t => sq (prefoot a i t)) 0 := by unfold sq dot; fun_prop
  have cv : ContinuousAt (fun t => sq (raw a i t)) 0 := by unfold sq dot; fun_prop
  have hp0 : 0<sq (prefoot a i 0) := by rw [prefoot_zero ha,ha.1]; norm_num
  have hv0 : 0<sq (raw a i 0) := by rw [raw_zero,ha.2.1]; norm_num
  filter_upwards [Filter.Tendsto.eventually cp (lt_mem_nhds hp0), Filter.Tendsto.eventually cv (lt_mem_nhds hv0)] with t ht hu
  change 0 < sq (prefoot a i t) at ht
  change 0 < sq (raw a i t) at hu
  refine ⟨normFactor_pos hu,normalized_sq ht,normalized_sq hu,?_⟩
  change dot (normalized (proj _ _)) (normalized _) = 0
  simp [normalized,proj_perp]

/-- Coefficient of t in the common normal at a parallel pair. -/
def firstNormal (a b : Axis) : V := cross (twist a) b.dir + cross a.dir (twist b)

/-- The remaining polynomial after stripping the common factor t from a zero
constant cross product. This definition works at t=0 without a quotient. -/
def normalTail (a b : Axis) (i j : ℕ) (t : ℝ) : V :=
  firstNormal a b +
  scale t (cross (moment i) b.dir + cross (twist a) (twist b) + cross a.dir (moment j)) +
  scale (t^2) (cross (moment i) (twist b) + cross (twist a) (moment j)) +
  scale (t^3) (cross (moment i) (moment j))

private theorem normal_expand (a b : Axis) (i j : ℕ) (t : ℝ) :
    cross (raw a i t) (raw b j t) =
      cross a.dir b.dir + scale t (normalTail a b i j t) := by
  apply Prod.ext <;> try apply Prod.ext <;>
    dsimp [raw,normalTail,firstNormal,cross,scale] <;> ring

private theorem scaled_of_parallel {u v : V} (hu : sq u=1) (h : cross u v=0) :
    v=scale (dot u v) u := by
  have id : v = scale (dot u v) u + cross (cross u v) u := by
    dsimp [sq,dot] at hu
    apply Prod.ext <;> try apply Prod.ext <;> dsimp [scale,dot,cross]
    · linear_combination -v.1*hu
    · linear_combination -v.2.1*hu
    · linear_combination -v.2.2*hu
  simpa [h,cross] using id

private theorem firstNormal_eq {a b : Axis} (ha : IsFrame a) (hb : IsFrame b)
    (h : cross a.dir b.dir=0) :
    firstNormal a b = scale (dot a.dir b.dir) (b.foot-a.foot) := by
  let r := dot a.dir b.dir
  have hv : b.dir=scale r a.dir := scaled_of_parallel ha.2.1 h
  have hunit := hb.2.1
  rw [hv,sq_scale,ha.2.1,mul_one] at hunit
  have hr : r≠0 := by intro hh; rw [hh] at hunit; norm_num at hunit
  have hpu := ha.2.2
  have hqu := hb.2.2
  rw [hv,dot_scale_right] at hqu
  have hqu' := (mul_eq_zero.mp hqu).resolve_left hr
  have hu := ha.2.1
  change firstNormal a b = scale r (b.foot-a.foot)
  unfold firstNormal twist
  rw [hv]
  dsimp [sq,dot] at hpu hqu' hu
  apply Prod.ext <;> try apply Prod.ext <;> dsimp [scale,cross]
  · linear_combination r*((b.foot.1-a.foot.1)*hu + a.dir.1*(hpu-hqu'))
  · linear_combination r*((b.foot.2.1-a.foot.2.1)*hu + a.dir.2.1*(hpu-hqu'))
  · linear_combination r*((b.foot.2.2-a.foot.2.2)*hu + a.dir.2.2*(hpu-hqu'))

private theorem normalTail_cont (a b : Axis) (i j : ℕ) :
    Continuous (normalTail a b i j) := by unfold normalTail scale; fun_prop

private theorem sq_pos_of_ne {v : V} (h : v≠0) : 0<sq v := by
  by_contra! hn
  unfold sq dot at hn
  have hx : v.1=0 := by
    by_contra hh; nlinarith [sq_nonneg v.2.1,sq_nonneg v.2.2,sq_pos_of_ne_zero hh]
  have hy : v.2.1=0 := by
    by_contra hh; nlinarith [sq_nonneg v.1,sq_nonneg v.2.2,sq_pos_of_ne_zero hh]
  have hz : v.2.2=0 := by
    by_contra hh; nlinarith [sq_nonneg v.1,sq_nonneg v.2.1,sq_pos_of_ne_zero hh]
  exact h (Prod.ext hx (Prod.ext hy hz))

/-- Scaling a normal by any nonzero factor preserves the strict distance
comparison. -/
private theorem scale_margin {p v : V} {δ r : ℝ} (hr : r≠0)
    (h : δ^2*sq v < dot p v^2) : δ^2*sq (scale r v) < dot p (scale r v)^2 := by
  rw [sq_scale,dot_scale_right,mul_pow]
  nlinarith [mul_pos (sq_pos_of_ne_zero hr) (sub_pos.mpr h)]

private theorem pair_eventually (a b : Axis) (i j : ℕ) (ha : IsFrame a) (hb : IsFrame b)
    {d δ : ℝ} (hδ : 0≤δ) (hlt : δ<d) (h : WeakPair d a b) :
    ∀ᶠ t : ℝ in 𝓝 0, t≠0 → StrictPair δ (curve a i t) (curve b j t) := by
  let P := fun t => (curve a i t).foot-(curve b j t).foot
  let W := fun t => cross (raw a i t) (raw b j t)
  have hp : ContinuousAt P 0 := (foot_cont a i ha).sub (foot_cont b j hb)
  have hp0 : P 0=a.foot-b.foot := by simp [P,foot_zero a i ha,foot_zero b j hb]
  have hd : δ^2<d^2 := by nlinarith [mul_pos (sub_pos.mpr hlt) (show 0<d+δ by linarith)]
  have chord : δ^2<sq (P 0) := by rw [hp0]; exact hd.trans_le h.1
  have hch : ContinuousAt (fun t => sq (P t)) 0 := by unfold sq dot; fun_prop
  have nearCh := Filter.Tendsto.eventually hch (lt_mem_nhds chord)
  have strict_cont (Z : ℝ → V) (hz : ContinuousAt Z 0)
      (initial : δ^2*sq (Z 0) < dot (P 0) (Z 0)^2) :
      ∀ᶠ t in 𝓝 (0:ℝ), δ^2*sq (Z t) < dot (P t) (Z t)^2 := by
    have hfun : ContinuousAt (fun t => dot (P t) (Z t)^2-δ^2*sq (Z t)) 0 := by
      unfold sq dot; fun_prop
    exact (Filter.Tendsto.eventually hfun (lt_mem_nhds (sub_pos.mpr initial))).mono (fun _ ht => sub_pos.mp ht)
  have nearN : ∀ᶠ t in 𝓝 (0:ℝ), t≠0 → δ^2*sq (W t)<dot (P t) (W t)^2 := by
    by_cases hpairs : cross a.dir b.dir=0
    · let F := normalTail a b i j
      let r := dot a.dir b.dir
      have hv := scaled_of_parallel ha.2.1 hpairs
      have hr : r≠0 := by
        intro hr
        have hzero : b.dir=0 := by rw [show b.dir=scale r a.dir from hv,hr,scale_zero]
        have hh := hb.2.1; simp [hzero,sq,dot] at hh
      have hbase : F 0=scale (-r) (P 0) := by
        rw [hp0]
        simp only [F,normalTail,zero_pow (by decide : 2 ≠ 0),zero_pow (by decide : 3 ≠ 0),
          scale_zero,add_zero,firstNormal_eq ha hb hpairs]
        apply Prod.ext <;> try apply Prod.ext <;> dsimp [scale,r] <;> ring
      have hsq : 0<sq (P 0) := lt_of_le_of_lt (sq_nonneg δ) chord
      have hraw : δ^2*sq (P 0)<dot (P 0) (P 0)^2 := by
        exact (show δ^2*sq (P 0)<sq (P 0)^2 by nlinarith [mul_pos hsq (sub_pos.mpr chord)])
      have hini : δ^2*sq (F 0)<dot (P 0) (F 0)^2 := by rw [hbase]; exact scale_margin (neg_ne_zero.mpr hr) hraw
      filter_upwards [strict_cont F (normalTail_cont a b i j).continuousAt hini] with t ht hne
      have hid : W t=scale t (F t) := by simp [W,F,normal_expand,hpairs]
      rw [hid]; exact scale_margin hne ht
    · have hz : 0<sq (W 0) := by simpa [W] using sq_pos_of_ne hpairs
      have ini : δ^2*sq (W 0)<dot (P 0) (W 0)^2 := by
        rw [hp0]; simp only [W,raw_zero] at hz ⊢
        exact (mul_lt_mul_of_pos_right hd hz).trans_le h.2
      have cW : ContinuousAt W 0 := by
        have h1 := (raw_cont a i).continuousAt (x:=0)
        have h2 := (raw_cont b j).continuousAt (x:=0)
        unfold W cross; fun_prop
      exact (strict_cont W cW ini).mono fun _ ht _ => ht
  filter_upwards [nearCh,nearN,regular a i ha,regular b j hb] with t ht hn hu hv hne
  refine ⟨ht, ?_⟩
  change δ^2*sq (cross (normalized _) (normalized _)) < dot (P t) (cross (normalized _) (normalized _))^2
  simp only [normalized,cross_scale]
  exact scale_margin (mul_ne_zero hu.1.ne' hv.1.ne') (hn hne)

private def coef (a : Axis) (i : ℕ) : Fin 3 → V := ![a.dir,twist a,moment i]

private def detPoly (a b c : Axis) (i j k : ℕ) : Polynomial ℝ :=
  ∑ r : Fin 3, ∑ s : Fin 3, ∑ h : Fin 3,
    Polynomial.monomial (r.val+s.val+h.val)
      (det (coef a i r) (coef b j s) (coef c k h))

private theorem detPoly_eval (a b c : Axis) (i j k : ℕ) (t : ℝ) :
    (detPoly a b c i j k).eval t = det (raw a i t) (raw b j t) (raw c k t) := by
  simp [detPoly,Fin.sum_univ_three,coef,Polynomial.eval_monomial,det,dot,cross,raw,scale] <;> ring

private theorem detPoly_six (a b c : Axis) (i j k : ℕ) :
    (detPoly a b c i j k).coeff 6 = ((j:ℝ)-i)*((k:ℝ)-i)*((k:ℝ)-j) := by
  norm_num [detPoly,Fin.sum_univ_three,coef,Polynomial.coeff_monomial,det,dot,cross,moment]
  <;> ring

private theorem det_near (a b c : Axis) (i j k : ℕ) (hij : i<j) (hjk : j<k) :
    ∀ᶠ t in 𝓝 (0:ℝ), t≠0 → det (raw a i t) (raw b j t) (raw c k t)≠0 := by
  classical
  let f := detPoly a b c i j k
  have hi : (i:ℝ)<j := by exact_mod_cast hij
  have hj : (j:ℝ)<k := by exact_mod_cast hjk
  have hp : f≠0 := by
    intro hf
    have h := detPoly_six a b c i j k
    change f.coeff 6 = _ at h
    rw [hf] at h
    simp only [Polynomial.coeff_zero] at h
    exact (ne_of_gt (mul_pos (mul_pos (sub_pos.mpr hi) (sub_pos.mpr (hi.trans hj)))
      (sub_pos.mpr hj))) h.symm
  let B : Set ℝ := (f.roots.toFinset : Set ℝ) \ {0}
  have hfin : B.Finite := f.roots.toFinset.finite_toSet.subset (fun _ hx => hx.1)
  have hopen : Bᶜ ∈ 𝓝 (0:ℝ) := hfin.isClosed.isOpen_compl.mem_nhds (by simp [B])
  filter_upwards [hopen] with t ht hne hdet
  have hroot : f.IsRoot t := (detPoly_eval a b c i j k t).trans hdet
  exact ht ⟨by simpa using (Polynomial.mem_roots hp).mpr hroot, hne⟩

/-- Genericity and clearance hold together on an entire punctured neighborhood,
even if the original packing includes parallel or antiparallel directions. -/
theorem generic_curve {n : ℕ} (A : Fin n → Axis) {d δ : ℝ}
    (hδ : 0≤δ) (hlt : δ<d) (frames : ∀ i, IsFrame (A i))
    (initial : ∀ i j, i<j → WeakPair d (A i) (A j)) :
    ∀ᶠ t in 𝓝 (0:ℝ), t≠0 →
      (∀ i, IsFrame (curve (A i) i t)) ∧
      (∀ i j, i<j → StrictPair δ (curve (A i) i t) (curve (A j) j t)) ∧
      (∀ i j k, i<j → j<k → det (curve (A i) i t).dir (curve (A j) j t).dir
                                  (curve (A k) k t).dir≠0) := by
  classical
  have regs : ∀ᶠ t in 𝓝 (0:ℝ), ∀ i, 0<normFactor (raw (A i) i t) ∧
      IsFrame (curve (A i) i t) :=
    Filter.eventually_all.mpr fun i => regular _ _ (frames i)
  have pairs : ∀ᶠ t in 𝓝 (0:ℝ), ∀ i j : Fin n, i<j → t≠0 →
      StrictPair δ (curve (A i) i t) (curve (A j) j t) := by
    refine Filter.eventually_all.mpr fun i => Filter.eventually_all.mpr fun j => ?_
    by_cases h : i<j
    · exact (pair_eventually _ _ i j (frames i) (frames j) hδ hlt (initial i j h)).mono
        fun _ hp _ => hp
    · exact Filter.Eventually.of_forall (by simp [h])
  have dets : ∀ᶠ t in 𝓝 (0:ℝ), ∀ i j k : Fin n, i<j → j<k → t≠0 →
      det (raw (A i) i t) (raw (A j) j t) (raw (A k) k t)≠0 := by
    refine Filter.eventually_all.mpr fun i => Filter.eventually_all.mpr fun j =>
      Filter.eventually_all.mpr fun k => ?_
    by_cases h : i<j
    · by_cases h' : j<k
      · exact (det_near _ _ _ i j k h h').mono fun _ hx _ _ => hx
      · exact Filter.Eventually.of_forall (by simp [h'])
    · exact Filter.Eventually.of_forall (by simp [h])
  filter_upwards [regs,pairs,dets] with t hr hp hd hn
  refine ⟨fun i => (hr i).2,fun i j h => hp i j h hn,?_⟩
  intro i j k hij hjk
  have hv := hd i j k hij hjk hn
  change det (normalized _) (normalized _) (normalized _) ≠ 0
  simpa only [det,normalized,cross_scale,dot_scale_left,dot_scale_right,mul_ne_zero_iff] using
    (show normFactor (raw (A i) i t) ≠ 0 ∧
      (normFactor (raw (A j) j t) ≠ 0 ∧ normFactor (raw (A k) k t) ≠ 0) ∧
      det (raw (A i) i t) (raw (A j) j t) (raw (A k) k t) ≠ 0
      from ⟨(hr i).1.ne',⟨(hr j).1.ne',(hr k).1.ne'⟩,hv⟩)

theorem exists_generic {n : ℕ} (A : Fin n → Axis) {d δ : ℝ}
    (hδ : 0≤δ) (hlt : δ<d) (frames : ∀ i, IsFrame (A i))
    (initial : ∀ i j, i<j → WeakPair d (A i) (A j)) :
    ∃ B : Fin n → Axis, (∀ i, IsFrame (B i)) ∧
      (∀ i j, i<j → StrictPair δ (B i) (B j)) ∧
      (∀ i j k, i<j → j<k → det (B i).dir (B j).dir (B k).dir≠0) := by
  have hn := generic_curve A hδ hlt frames initial
  have hp := hn.filter_mono (nhdsWithin_le_nhds (s:=Set.Ioi (0:ℝ)))
  have ht : ∀ᶠ t in 𝓝[Set.Ioi (0:ℝ)] 0, 0<t := self_mem_nhdsWithin
  obtain ⟨t, hg, hpos⟩ := (hp.and ht).exists
  exact ⟨fun i => curve (A i) i t,hg hpos.ne'⟩

/-- The rational clearance used in the nine-axis decision catalogue is strictly
below the normalized octagonal clearance. -/
theorem rational_lt_octagon : (153/200 : ℝ) < Real.sqrt (2-Real.sqrt 2) := by
  have h := Real.sq_sqrt (show 0 ≤ (2:ℝ) by norm_num)
  have hx := Real.sqrt_nonneg (2:ℝ)
  have he : Real.sqrt 2 < 14143/10000 := by
    by_contra! hh
    nlinarith [mul_nonneg (sub_nonneg.mpr hh) (show 0≤Real.sqrt 2+14143/10000 by positivity)]
  exact (Real.lt_sqrt (by norm_num : 0 ≤ (153/200:ℝ))).2 (by linarith)

theorem nine_generic (A : Fin 9 → Axis) (frames : ∀ i, IsFrame (A i))
    (initial : ∀ i j, i<j → WeakPair (Real.sqrt (2-Real.sqrt 2)) (A i) (A j)) :
    ∃ B : Fin 9 → Axis, (∀ i, IsFrame (B i)) ∧
      (∀ i j, i<j → StrictPair (153/200) (B i) (B j)) ∧
      (∀ i j k, i<j → j<k → det (B i).dir (B j).dir (B k).dir≠0) :=
  exists_generic A (by norm_num) rational_lt_octagon frames initial

/-- Displacement between arbitrary points of the two affine lines. -/
def displacement (a b : Axis) (s t : ℝ) :=
  (a.foot-b.foot) + scale s a.dir - scale t b.dir

def AlongLines (d : ℝ) (a b : Axis) : Prop :=
  ∀ s t : ℝ, d^2 ≤ sq (displacement a b s t)

/-- Cramer's identity for the basis u, v, u×v. This form needs no division. -/
private theorem cramer (p u v : V) :
    let n := cross u v
    scale (sq n) p - scale (dot p (cross v n)) u - scale (dot p (cross n u)) v =
      scale (dot p n) n := by
  apply Prod.ext <;> try apply Prod.ext <;> dsimp [sq,dot,scale,cross] <;> ring

theorem weakPair_of_alongLines {a b : Axis} {d : ℝ} (h : AlongLines d a b) :
    WeakPair d a b := by
  refine ⟨by simpa [displacement] using h 0 0, ?_⟩
  let n := cross a.dir b.dir
  let p := a.foot-b.foot
  change d^2*sq n ≤ dot p n ^ 2
  by_cases hz : n=0
  · simp [hz,sq,dot]
  have hn := sq_pos_of_ne hz
  let s := -(dot p (cross b.dir n))/sq n
  let t := (dot p (cross n a.dir))/sq n
  have sid : dot p (cross b.dir n) = -((sq n)*s) := by dsimp [s]; field_simp [hn.ne'] <;> ring
  have tid : (sq n)*t=dot p (cross n a.dir) := by dsimp [t]; field_simp [hn.ne']
  have hid : scale (sq n) (displacement a b s t) = scale (dot p n) n := by
    calc
      _ = scale (sq n) p - scale (dot p (cross b.dir n)) a.dir -
            scale (dot p (cross n a.dir)) b.dir := by
            rw [sid,←tid]
            apply Prod.ext <;> try apply Prod.ext <;> dsimp [p,displacement,scale] <;> ring
      _ = _ := cramer p a.dir b.dir
  have hsq := congrArg sq hid
  simp only [sq_scale] at hsq
  have heq : sq n * sq (displacement a b s t) = dot p n ^ 2 := by
    apply (mul_left_cancel₀ hn.ne')
    nlinarith only [hsq]
  calc d^2*sq n ≤ sq (displacement a b s t)*sq n :=
         mul_le_mul_of_nonneg_right (h s t) hn.le
       _ = _ := by rw [mul_comm,heq]

private theorem dot_cross_displacement (a b : Axis) (s t : ℝ) :
    dot (displacement a b s t) (cross a.dir b.dir) =
      dot (a.foot-b.foot) (cross a.dir b.dir) := by
  dsimp [displacement,scale,dot,cross]; ring

private theorem dot_sq_le (v w : V) : dot v w^2 ≤ sq v*sq w := by
  unfold sq dot
  nlinarith [sq_nonneg (v.1*w.2.1-v.2.1*w.1),sq_nonneg (v.1*w.2.2-v.2.2*w.1),
             sq_nonneg (v.2.1*w.2.2-v.2.2*w.2.1)]

theorem strictPair_alongLines {a b : Axis} {δ : ℝ} (h : StrictPair δ a b) (s t : ℝ) :
    δ^2 < sq (displacement a b s t) := by
  let n := cross a.dir b.dir
  have hh := h.2
  change δ^2*sq n < dot (a.foot-b.foot) n^2 at hh
  have hn : n≠0 := by
    intro hz
    simp [hz,sq,dot] at hh
  have he := dot_sq_le (displacement a b s t) n
  rw [show dot (displacement a b s t) n = dot (a.foot-b.foot) n from
    dot_cross_displacement a b s t] at he
  exact (mul_lt_mul_right (sq_pos_of_ne hn)).mp (hh.trans_le he)

/-- A packing of physical lines yields generic physical lines at every
strictly smaller nonnegative clearance. The statement quantifies over every
pair of real line parameters, with no nonparallel assumptions on A. -/
theorem generic_from_lines {n : ℕ} (A : Fin n → Axis) {d δ : ℝ}
    (hδ : 0≤δ) (hlt : δ<d) (frames : ∀ i, IsFrame (A i))
    (initial : ∀ i j, i<j → AlongLines d (A i) (A j)) :
    ∃ B : Fin n → Axis, (∀ i, IsFrame (B i)) ∧
      (∀ i j, i<j → ∀ s t : ℝ, δ^2 < sq (displacement (B i) (B j) s t)) ∧
      (∀ i j k, i<j → j<k → det (B i).dir (B j).dir (B k).dir≠0) := by
  obtain ⟨B,hB,distances,generic⟩ := exists_generic A hδ hlt frames
    (fun i j hij => weakPair_of_alongLines (initial i j hij))
  exact ⟨B,hB,fun i j h => strictPair_alongLines (distances i j h),generic⟩

/-- A generic exclusion at the rational threshold rules out every arrangement
at the insertion threshold, including all parallel boundary strata. -/
theorem no_nine_of_generic_exclusion
    (exclude : ∀ B : Fin 9 → Axis, (∀ i, IsFrame (B i)) →
      (∀ i j k, i<j → j<k → det (B i).dir (B j).dir (B k).dir≠0) →
      ¬ (∀ i j, i<j → StrictPair (153/200) (B i) (B j))) :
    ¬ ∃ A : Fin 9 → Axis, (∀ i, IsFrame (A i)) ∧
      (∀ i j, i<j → WeakPair (Real.sqrt (2-Real.sqrt 2)) (A i) (A j)) := by
  rintro ⟨A,frames,initial⟩
  obtain ⟨B,hB,distances,generic⟩ := nine_generic A frames initial
  exact exclude B hB generic distances

/-- Rational search level immediately below the octagonal clearance. -/
def commonSearchThreshold : ℝ := 127031 / 165974

/-- Explicit deficit for a generic nine-axis packing containing a homogeneous eight. -/
def homogeneousClearanceGap : ℝ := 8 / 10^11

private theorem root_lt_of_square_bound {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (bound : x < y^2) : Real.sqrt x < y := by
  by_contra! reversed
  have product := mul_nonneg (sub_nonneg.mpr reversed) (add_nonneg (Real.sqrt_nonneg x) hy)
  nlinarith only [Real.sq_sqrt hx, bound, product]

private theorem lt_root_of_square_bound {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (bound : x^2 < y) : x < Real.sqrt y := by
  by_contra! reversed
  have product := mul_nonneg (sub_nonneg.mpr reversed) (add_nonneg hx (Real.sqrt_nonneg y))
  nlinarith only [Real.sq_sqrt hy, bound, product]

/-- Both endpoints follow by squaring twice, using exact rational arithmetic. -/
theorem common_search_bracket :
    commonSearchThreshold < Real.sqrt (2 - Real.sqrt 2) ∧
    Real.sqrt (2 - Real.sqrt 2) < commonSearchThreshold + homogeneousClearanceGap := by
  have rootTwo : Real.sqrt 2 < 2 :=
    root_lt_of_square_bound (by norm_num) (by norm_num) (by norm_num)
  have radicand : 0 ≤ 2 - Real.sqrt 2 := by linarith
  have lower : Real.sqrt 2 < 2 - commonSearchThreshold^2 := by
    apply root_lt_of_square_bound <;> norm_num [commonSearchThreshold]
  have upper : 2 - (commonSearchThreshold + homogeneousClearanceGap)^2 < Real.sqrt 2 := by
    apply lt_root_of_square_bound <;> norm_num [commonSearchThreshold, homogeneousClearanceGap]
  constructor
  · apply lt_root_of_square_bound (by norm_num [commonSearchThreshold]) radicand
    linarith only [lower]
  · apply root_lt_of_square_bound radicand (by norm_num [commonSearchThreshold, homogeneousClearanceGap])
    linarith only [upper]

/-- Places the geometric band test below the proven gap and the common search
level strictly inside that gap. -/
theorem explicit_gap_levels :
    (7653 / 10000 : ℝ) < Real.sqrt (2 - Real.sqrt 2) - homogeneousClearanceGap ∧
    Real.sqrt (2 - Real.sqrt 2) - homogeneousClearanceGap < commonSearchThreshold ∧
    commonSearchThreshold < Real.sqrt (2 - Real.sqrt 2) := by
  obtain ⟨lower, upper⟩ := common_search_bracket
  have room : (7653 / 10000 : ℝ) + homogeneousClearanceGap < commonSearchThreshold := by
    norm_num [commonSearchThreshold, homogeneousClearanceGap]
  exact ⟨by linarith only [room, lower], by linarith only [upper], lower⟩

/-- Numerical margins used for nine flattened axes and an outsider projected
against one of the two four-axis bundles. -/
theorem flattening_clearance_margins :
    (44 / 63 : ℝ) < 7653 / 10000 - 6409 / 100000 ∧
    (3 / 5 : ℝ) < 153 / 200 - (8 / 10^7 + 8 / 75) := by
  constructor <;> norm_num

/-- A nine-axis witness at the target would satisfy the strict generic search
at the same rational level used by the six sign-class exclusions. -/
theorem nine_generic_at_common_threshold (A : Fin 9 → Axis) (frames : ∀ i, IsFrame (A i))
    (initial : ∀ i j, i<j → WeakPair (Real.sqrt (2-Real.sqrt 2)) (A i) (A j)) :
    ∃ B : Fin 9 → Axis, (∀ i, IsFrame (B i)) ∧
      (∀ i j, i<j → StrictPair commonSearchThreshold (B i) (B j)) ∧
      (∀ i j k, i<j → j<k → det (B i).dir (B j).dir (B k).dir≠0) :=
  exists_generic A (by norm_num [commonSearchThreshold]) common_search_bracket.1 frames initial

/-! Fixed-foot rigidity for a split parallel pair. Choose coordinates so the
common oriented direction is vertical. At foot (x,y,0), the perturbed raw
direction with slope a is (a*y,-a*x,1). -/

def splitNormalSq (c a b : ℝ) : ℝ :=
  a^2 + b^2 - 2*c*a*b + (1-c^2)*a^2*b^2

def splitDistanceSq (c a b : ℝ) : ℝ :=
  ((1-c)*(a+b))^2 / splitNormalSq c a b

theorem vertical_split_pair (x y s t a b : ℝ)
    (hp : x^2+y^2=1) (hq : s^2+t^2=1) :
    let p : V := (x,y,0)
    let q : V := (s,t,0)
    let u : V := (a*y,-a*x,1)
    let v : V := (b*t,-b*s,1)
    let c := x*s+y*t
    dot (p-q) (cross u v) = -(1-c)*(a+b) ∧
      sq (cross u v) = splitNormalSq c a b := by
  have area : (x*t-y*s)^2 = 1-(x*s+y*t)^2 := by
    linear_combination (s^2+t^2)*hp + hq
  constructor
  · dsimp [dot,cross]
    linear_combination -a*hp - b*hq
  · dsimp [sq,dot,cross,splitNormalSq]
    linear_combination a^2*hp + b^2*hq + (a*b)^2*area

/-- The relative loss vanishes only when both angular slopes are zero,
except at antipodal feet. This version does not divide by a vanishing normal. -/
theorem split_loss_identity (c a b : ℝ) :
    2*(1-c)*splitNormalSq c a b - ((1-c)*(a+b))^2 =
      (1-c^2)*((a-b)^2 + 2*(1-c)*a^2*b^2) := by
  unfold splitNormalSq
  ring

private theorem split_cos_pos {c : ℝ} (hl : -1<c) (hu : c<1) : 0<1-c^2 := by
  nlinarith only [mul_pos (show 0<1+c by linarith) (sub_pos.mpr hu)]

theorem split_normal_pos {c a b : ℝ} (hl : -1<c) (hu : c<1)
    (hne : a ≠ 0 ∨ b ≠ 0) : 0 < splitNormalSq c a b := by
  have hc := split_cos_pos hl hu
  have factor : splitNormalSq c a b =
      (a-c*b)^2 + (1-c^2)*(1+a^2)*b^2 := by unfold splitNormalSq; ring
  rw [factor]
  by_cases hb : b=0
  · have ha : a≠0 := hne.resolve_right (not_not.mpr hb)
    simpa [hb] using sq_pos_of_ne_zero ha
  · have hfactor : 0 < 1+a^2 := by positivity
    exact add_pos_of_nonneg_of_pos (sq_nonneg _)
      (mul_pos (mul_pos hc hfactor) (sq_pos_of_ne_zero hb))

/-- An active nonantipodal pair cannot even be split at its original clearance
while keeping the two feet fixed. -/
theorem split_strict_loss {c a b : ℝ} (hl : -1<c) (hu : c<1)
    (hne : a ≠ 0 ∨ b ≠ 0) : splitDistanceSq c a b < 2*(1-c) := by
  have hc := split_cos_pos hl hu
  have hn := split_normal_pos hl hu hne
  have remainder : 0 < (a-b)^2 + 2*(1-c)*a^2*b^2 := by
    by_cases hab : a=b
    · subst b
      have ha : a≠0 := hne.elim id id
      have hpow := sq_pos_of_ne_zero ha
      have hs := sub_pos.mpr hu
      positivity
    · have hs := (sub_pos.mpr hu).le
      exact add_pos_of_pos_of_nonneg (sq_pos_of_ne_zero (sub_ne_zero.mpr hab))
        (by positivity)
  unfold splitDistanceSq
  apply (div_lt_iff₀ hn).2
  nlinarith only [split_loss_identity c a b, mul_pos hc remainder]

/-- As the squared clearance tends to the original squared chord, the ratio
(a-b)^2/(a^2+b^2) tends to zero. This pointwise bound is uniform in both
slopes in the indicated chart. -/
theorem split_rigidity_bound {c a b : ℝ} (hl : -1<c) (hu : c<1)
    (hb : b^2≤1) (hne : a≠0 ∨ b≠0) :
    (a-b)^2 / (a^2+b^2) ≤
      3*(2*(1-c)-splitDistanceSq c a b)/(1-c^2) := by
  have hc := split_cos_pos hl hu
  have hn := split_normal_pos hl hu hne
  have hs : 0<a^2+b^2 := hne.elim
    (fun ha => add_pos_of_pos_of_nonneg (sq_pos_of_ne_zero ha) (sq_nonneg _))
    (fun h => add_pos_of_nonneg_of_pos (sq_nonneg _) (sq_pos_of_ne_zero h))
  have hsum : 0 ≤ a^2+2*c*a*b+b^2 := by
    nlinarith only [sq_nonneg (a+c*b),mul_nonneg hc.le (sq_nonneg b)]
  have hupper : splitNormalSq c a b ≤ 3*(a^2+b^2) := by
    unfold splitNormalSq
    nlinarith only [hsum,mul_nonneg (sq_nonneg a) (sub_nonneg.mpr hb),
      sq_nonneg (c*a*b),sq_nonneg b]
  have hd := (split_strict_loss hl hu hne).le
  have heq : splitDistanceSq c a b * splitNormalSq c a b = ((1-c)*(a+b))^2 := by
    unfold splitDistanceSq
    exact div_mul_cancel₀ _ hn.ne'
  have hrest : 0 ≤ (1-c^2)*(2*(1-c)*a^2*b^2) := by
    have h := (sub_pos.mpr hu).le
    positivity
  apply (le_div_iff₀ hc).2
  rw [div_mul_eq_mul_div]
  apply (div_le_iff₀ hs).2
  nlinarith only [split_loss_identity c a b, heq, hrest,
    mul_le_mul_of_nonneg_left hupper (sub_nonneg.mpr hd)]

theorem split_slopes_synchronize {c : ℝ} (hl : -1<c) (hu : c<1)
    (a b : ℕ → ℝ)
    (regular : ∀ᶠ n in atTop, (b n)^2 ≤ 1 ∧ (a n≠0 ∨ b n≠0))
    (recovered : Tendsto (fun n => splitDistanceSq c (a n) (b n))
      atTop (𝓝 (2*(1-c)))) :
    Tendsto (fun n => (a n-b n)^2/((a n)^2+(b n)^2)) atTop (𝓝 0) := by
  apply squeeze_zero' (Filter.Eventually.of_forall fun n =>
    div_nonneg (sq_nonneg _) (add_nonneg (sq_nonneg _) (sq_nonneg _)))
    (regular.mono fun n h => split_rigidity_bound hl hu h.1 h.2)
  have h : Tendsto (fun n => 3*(2*(1-c)-splitDistanceSq c (a n) (b n))/(1-c^2))
      atTop (𝓝 ((3:ℝ)*(2*(1-c)-2*(1-c))/(1-c^2))) :=
    (tendsto_const_nhds.mul (tendsto_const_nhds.sub recovered)).div_const _
  simpa using h

/-- When the segment between the two feet realizes the full clearance,
it is perpendicular to both physical line directions. -/
theorem normal_at_full_chord {a b : Axis} (ha : IsFrame a) (hb : IsFrame b)
    (minimumAtFeet : ∀ s t : ℝ, sq (a.foot-b.foot) ≤ sq (displacement a b s t)) :
    dot (a.foot-b.foot) a.dir = 0 ∧ dot (a.foot-b.foot) b.dir = 0 := by
  let p := a.foot-b.foot
  have first (s : ℝ) : sq (displacement a b s 0) =
      sq p + 2*s*dot p a.dir + s^2*sq a.dir := by
    dsimp [p,displacement,scale,sq,dot]
    ring
  have second (t : ℝ) : sq (displacement a b 0 t) =
      sq p - 2*t*dot p b.dir + t^2*sq b.dir := by
    dsimp [p,displacement,scale,sq,dot]
    ring
  constructor
  · change dot p a.dir = 0
    by_contra h
    have hmin := minimumAtFeet (-dot p a.dir) 0
    rw [first,ha.2.1] at hmin
    change sq p ≤ _ at hmin
    nlinarith only [hmin,sq_pos_of_ne_zero h]
  · change dot p b.dir = 0
    by_contra h
    have hmin := minimumAtFeet 0 (dot p b.dir)
    rw [second,hb.2.1] at hmin
    change sq p ≤ _ at hmin
    nlinarith only [hmin,sq_pos_of_ne_zero h]

end CylinderPacking.GenericPerturbation
