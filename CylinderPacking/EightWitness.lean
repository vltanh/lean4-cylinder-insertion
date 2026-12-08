module

public import CylinderPacking.Asymptotic

/-! Rational quaternion frames and exact pairwise separation for eight cylinders. -/

@[expose] public section
namespace CylinderPacking.EightWitness

structure V where
  x : ℚ
  y : ℚ
  z : ℚ

def dot (u v : V) : ℚ := u.x * v.x + u.y * v.y + u.z * v.z

def cross (u v : V) : V :=
  ⟨u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x⟩

def sub (u v : V) : V := ⟨u.x - v.x, u.y - v.y, u.z - v.z⟩

def turn (u : V) : V := ⟨-u.y, u.x, -u.z⟩

structure Axis where
  foot : V
  dir : V

def frame (a b c d : ℚ) : Axis :=
  let s := a ^ 2 + b ^ 2 + c ^ 2 + d ^ 2
  ⟨⟨(a ^ 2 + b ^ 2 - c ^ 2 - d ^ 2) / s, 2 * (b * c + a * d) / s, 2 * (b * d - a * c) / s⟩,
   ⟨2 * (b * c - a * d) / s, (a ^ 2 - b ^ 2 + c ^ 2 - d ^ 2) / s, 2 * (c * d + a * b) / s⟩⟩

def turnN : ℕ → Axis → Axis
  | 0, L => L
  | k + 1, L => turnN k ⟨turn L.foot, turn L.dir⟩

def axis (i : Fin 8) : Axis :=
  let seed := if i.val < 4
    then frame 100000000 50745414 (-49193607) 24963500
    else frame 18228305 (-23605213) (-5534999) 100000000
  turnN (i.val % 4) seed

def radius : ℚ := 70667445568 / 100000000000

/-- A positive rational margin proves the strict inequality at the advertised radius. -/
def witnessRadius : ℚ := radius + 1 / 10 ^ 12
def clearance : ℚ := 2 * witnessRadius / (1 + witnessRadius)

theorem tangent_frames : ∀ i : Fin 8,
    dot (axis i).foot (axis i).foot = 1 ∧
    dot (axis i).dir (axis i).dir = 1 ∧
    dot (axis i).foot (axis i).dir = 0 := by
  decide +kernel

theorem pair_clearances : ∀ i j : Fin 8, i < j →
    let normal := cross (axis i).dir (axis j).dir
    0 < dot normal normal ∧
      clearance ^ 2 * dot normal normal <
        (dot (sub (axis i).foot (axis j).foot) normal) ^ 2 := by
  decide +kernel

open CylinderPacking.Asymptotic in
def liftAxis (a : Axis) : CylinderPacking.Asymptotic.Axis :=
  ⟨((a.foot.x : ℝ), (a.foot.y : ℝ), (a.foot.z : ℝ)),
   ((a.dir.x : ℝ), (a.dir.y : ℝ), (a.dir.z : ℝ))⟩

private theorem cauchy3 (x y z a b c : ℝ) :
    (x * a + y * b + z * c) ^ 2 ≤ (x * x + y * y + z * z) * (a * a + b * b + c * c) := by
  nlinarith [sq_nonneg (x * b - y * a), sq_nonneg (y * c - z * b), sq_nonneg (z * a - x * c)]

private theorem pair_real {i j : Fin 8} (hij : i < j) :
    CylinderPacking.Asymptotic.Separated (liftAxis (axis i)) (liftAxis (axis j))
      (clearance : ℝ) := by
  let a := axis i
  let b := axis j
  let w := cross a.dir b.dir
  let D := dot w w
  let P := dot (sub a.foot b.foot) w
  obtain ⟨hd, hp⟩ := pair_clearances i j hij
  have hd' : 0 < (D : ℝ) := by exact_mod_cast hd
  have hp' : (clearance : ℝ) ^ 2 * (D : ℝ) < (P : ℝ) ^ 2 := by exact_mod_cast hp
  intro t u
  let v := CylinderPacking.Asymptotic.atParam (liftAxis a) t -
           CylinderPacking.Asymptotic.atParam (liftAxis b) u
  have proj : v.1 * (w.x : ℝ) + v.2.1 * (w.y : ℝ) + v.2.2 * (w.z : ℝ) = (P : ℝ) := by
    simp [v, P, w, sub, cross, dot, CylinderPacking.Asymptotic.atParam, liftAxis]
    ring
  have vel : (w.x : ℝ) * w.x + (w.y : ℝ) * w.y + (w.z : ℝ) * w.z = (D : ℝ) := by
    simp [D, dot]
  have hcs := cauchy3 v.1 v.2.1 v.2.2 (w.x : ℝ) (w.y : ℝ) (w.z : ℝ)
  rw [proj, vel] at hcs
  change (clearance : ℝ) ^ 2 ≤ CylinderPacking.Asymptotic.dot v v
  exact (lt_of_mul_lt_mul_right (hp'.trans_le hcs) hd'.le).le

theorem eight_radius : (70667445568 / 100000000000 : ℝ) < CylinderPacking.Asymptotic.R 8 := by
  have hf : (witnessRadius : ℝ) ∈ CylinderPacking.Asymptotic.Radii 8 := by
    refine ⟨by norm_num [witnessRadius, radius], fun i => liftAxis (axis i), ?_, ?_⟩
    · intro i
      obtain ⟨a, b, c⟩ := tangent_frames i
      unfold CylinderPacking.Asymptotic.Tangent liftAxis CylinderPacking.Asymptotic.dot
      dsimp
      unfold dot at a b c
      exact ⟨by exact_mod_cast a, by exact_mod_cast b, by exact_mod_cast c⟩
    · intro i j h
      have hc : (clearance : ℝ) = 2 * (witnessRadius : ℝ) / (1 + (witnessRadius : ℝ)) := by
        simp [clearance]
      rw [← hc]
      rcases lt_or_gt_of_ne h with h'|h'
      · exact pair_real h'
      · intro t u
        have hs := pair_real h' u t
        dsimp [CylinderPacking.Asymptotic.dot] at hs ⊢
        convert hs using 1; ring
  have hw := le_csSup (CylinderPacking.Asymptotic.radii_bounded 8 (by decide)) hf
  exact lt_of_lt_of_le (by norm_num [witnessRadius, radius]) hw

end CylinderPacking.EightWitness
