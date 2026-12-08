module

public import Mathlib

/-!
# Integer indices without small cube differences

A digit for radix `q^3` specifies its restricted units digit in radix `q`
and two unrestricted digits. The high block is any natural number.
The finite alphabet for radix 91 is from Lewko (2015), Theorem 4.
-/

@[expose] public section

namespace CylinderPacking.CubeDigits

structure Alphabet (q : ℕ) (D : Type*) where
  positive : 0 < q
  digit : D → ℕ
  bounded : ∀ v, digit v < q ^ 3
  distinct : Function.Injective digit
  detect : ∀ a b (t : ℤ),
    (q : ℤ) ∣ (digit a : ℤ) - (digit b : ℤ) - t ^ 3 → (q : ℤ) ∣ t

variable {q : ℕ} {D : Type*}

def index (C : Alphabet q D) :
    (k : ℕ) → (Fin k → D) → ℕ → ℕ
  | 0, _, high => high
  | k + 1, w, high =>
      C.digit (w 0) + q ^ 3 * index C k (fun i => w i.succ) high

private theorem radix_unique {B a b u v : ℤ} (hB : 0 < B)
    (ha : 0 ≤ a) (ha' : a < B) (hb : 0 ≤ b) (hb' : b < B)
    (h : a + B * u = b + B * v) : a = b ∧ u = v := by
  have huv : u = v := by
    rcases lt_trichotomy u v with huv | huv | huv
    · have hstep : u + 1 ≤ v := by omega
      have hmul := mul_le_mul_of_nonneg_left hstep hB.le
      nlinarith
    · exact huv
    · have hstep : v + 1 ≤ u := by omega
      have hmul := mul_le_mul_of_nonneg_left hstep hB.le
      nlinarith
  exact ⟨by simpa [huv] using h, huv⟩

theorem index_lt (C : Alphabet q D) (k : ℕ) (w : Fin k → D) (high : ℕ) :
    index C k w high < (q ^ 3) ^ k * (high + 1) := by
  induction k with
  | zero => simp [index]
  | succ k ih =>
    let tail := index C k (fun i => w i.succ) high
    have htail : tail + 1 ≤ (q ^ 3) ^ k * (high + 1) :=
      ih (fun i => w i.succ)
    calc
      index C (k + 1) w high = C.digit (w 0) + q ^ 3 * tail := rfl
      _ < q ^ 3 + q ^ 3 * tail := Nat.add_lt_add_right (C.bounded _) _
      _ = q ^ 3 * (tail + 1) := by ring
      _ ≤ q ^ 3 * ((q ^ 3) ^ k * (high + 1)) := Nat.mul_le_mul_left _ htail
      _ = (q ^ 3) ^ (k + 1) * (high + 1) := by rw [pow_succ]; ring

theorem index_injective (C : Alphabet q D) (k : ℕ) :
    Function.Injective (fun a : (Fin k → D) × ℕ => index C k a.1 a.2) := by
  induction k with
  | zero =>
    rintro ⟨u, b⟩ ⟨v, c⟩ h
    exact Prod.ext (Subsingleton.elim _ _) h
  | succ k ih =>
    rintro ⟨u, b⟩ ⟨v, c⟩ h
    let U := index C k (fun i => u i.succ) b
    let V := index C k (fun i => v i.succ) c
    change C.digit (u 0) + q ^ 3 * U = C.digit (v 0) + q ^ 3 * V at h
    have hz : (C.digit (u 0) : ℤ) + (q : ℤ) ^ 3 * (U : ℤ) =
        (C.digit (v 0) : ℤ) + (q : ℤ) ^ 3 * (V : ℤ) := by exact_mod_cast h
    have hq : 0 < (q : ℤ) := by exact_mod_cast C.positive
    obtain ⟨hd, ht⟩ := radix_unique (by positivity : 0 < (q : ℤ) ^ 3)
      (by positivity) (by exact_mod_cast C.bounded (u 0))
      (by positivity) (by exact_mod_cast C.bounded (v 0)) hz
    have hzero : u 0 = v 0 := C.distinct (by exact_mod_cast hd)
    have ht' : U = V := by exact_mod_cast ht
    have hrest : ((fun i : Fin k => u i.succ), b) =
        ((fun i : Fin k => v i.succ), c) := ih ht'
    apply Prod.ext
    · funext i
      refine Fin.cases hzero (fun j => ?_) i
      exact congrFun (congrArg Prod.fst hrest) j
    · exact congrArg (fun x : (Fin k → D) × ℕ => x.2) hrest

/-- A cube difference of two whole indices must come from a cube whose
root is divisible by q^k, even when their high blocks are unrelated. -/
theorem index_cube (C : Alphabet q D) (k : ℕ) (u v : Fin k → D)
    (b c : ℕ) (t : ℤ) (h : (index C k u b : ℤ) - index C k v c = t ^ 3) :
    (q : ℤ) ^ k ∣ t := by
  induction k generalizing b c t with
  | zero => simp
  | succ k ih =>
    let U := index C k (fun i => u i.succ) b
    let V := index C k (fun i => v i.succ) c
    change ((C.digit (u 0) + q ^ 3 * U : ℕ) : ℤ) -
      ((C.digit (v 0) + q ^ 3 * V : ℕ) : ℤ) = t ^ 3 at h
    push_cast at h
    have hm : (q : ℤ) ∣ (C.digit (u 0) : ℤ) - (C.digit (v 0) : ℤ) - t ^ 3 := by
      refine ⟨(q : ℤ) ^ 2 * ((V : ℤ) - U), ?_⟩
      linear_combination h
    obtain ⟨s, hs⟩ := C.detect (u 0) (v 0) t hm
    rw [hs] at h
    have hz : (C.digit (u 0) : ℤ) + (q : ℤ) ^ 3 * (U : ℤ) =
        (C.digit (v 0) : ℤ) + (q : ℤ) ^ 3 * ((V : ℤ) + s ^ 3) := by
      linear_combination h
    have hq : 0 < (q : ℤ) := by exact_mod_cast C.positive
    obtain ⟨_, ht⟩ := radix_unique (by positivity : 0 < (q : ℤ) ^ 3)
      (by positivity) (by exact_mod_cast C.bounded (u 0))
      (by positivity) (by exact_mod_cast C.bounded (v 0)) hz
    have htail : (U : ℤ) - V = s ^ 3 := by linarith
    obtain ⟨z, hz'⟩ := ih (fun i => u i.succ) (fun i => v i.succ) b c s htail
    refine ⟨z, ?_⟩
    rw [hs, hz', pow_succ]
    ring

def low91 : Fin 14 → ℕ := ![3, 19, 23, 25, 29, 35, 41, 47, 66, 72, 78, 84, 88, 90]

private theorem low91_lt : ∀ i, low91 i < 91 := by decide +kernel
private theorem low91_inj : ∀ i j, low91 i = low91 j → i = j := by decide +kernel

set_option maxRecDepth 8192 in
set_option maxHeartbeats 0 in
/-- A cube congruent to the difference of two allowed units digits has zero root modulo 91. -/
private theorem residue91 : ∀ (i j : Fin 14) (r : Fin 91),
    ((low91 i : ℤ) - (low91 j : ℤ) - (r.val : ℤ) ^ 3) % 91 = 0 →
    r.val = 0 := by decide +kernel

abbrev Digit91 := Fin 14 × Fin (91 ^ 2)
abbrev Word91 (k : ℕ) := Fin k → Digit91

def pack91 (a : Digit91) : ℕ := low91 a.1 + 91 * a.2.val

theorem pack91_detect (a b : Digit91) (t : ℤ)
    (h : (91 : ℤ) ∣ (pack91 a : ℤ) - (pack91 b : ℤ) - t ^ 3) : (91 : ℤ) ∣ t := by
  obtain ⟨n, hn⟩ := h
  unfold pack91 at hn
  push_cast at hn
  let z := t % 91
  have hz0 : 0 ≤ z := Int.emod_nonneg _ (by decide)
  have hz1 : z < 91 := Int.emod_lt_of_pos _ (by decide)
  let r : Fin 91 := ⟨z.toNat, by omega⟩
  have hr : (r.val : ℤ) = z := Int.toNat_of_nonneg hz0
  have hbase : t - z = 91 * (t / 91) := by dsimp [z]; omega
  have hpow : t ^ 3 - z ^ 3 = 91 * ((t / 91) * (t ^ 2 + t * z + z ^ 2)) := by
    calc
      _ = (t - z) * (t ^ 2 + t * z + z ^ 2) := by ring
      _ = _ := by rw [hbase]; ring
  have hdiv : (91 : ℤ) ∣ (low91 a.1 : ℤ) - (low91 b.1 : ℤ) - (r.val : ℤ) ^ 3 := by
    refine ⟨n - (a.2.val : ℤ) + (b.2.val : ℤ) + (t / 91) * (t ^ 2 + t * z + z ^ 2), ?_⟩
    rw [hr]
    linear_combination hn + hpow
  have hr0 := residue91 a.1 b.1 r (Int.emod_eq_zero_of_dvd hdiv)
  have hz : z = 0 := by rw [← hr, hr0]; norm_num
  exact ⟨t / 91, by omega⟩

def alphabet91 : Alphabet 91 Digit91 where
  positive := by decide
  digit := pack91
  bounded := by
    intro a
    have h₁ := low91_lt a.1
    have h₂ := a.2.isLt
    change low91 a.1 + 91 * a.2.val < 753571
    norm_num at h₂
    omega
  distinct := by
    intro a b h
    change low91 a.1 + 91 * a.2.val = low91 b.1 + 91 * b.2.val at h
    have ha := low91_lt a.1
    have hb := low91_lt b.1
    have hh : a.2.val = b.2.val := by omega
    exact Prod.ext (low91_inj _ _ (by omega)) (Fin.ext hh)
  detect := pack91_detect

abbrev index91 (k : ℕ) (w : Word91 k) (high : ℕ) : ℕ :=
  index alphabet91 k w high

theorem index91_lt (k : ℕ) (w : Word91 k) (high : ℕ) :
    index91 k w high < (91 ^ 3) ^ k * (high + 1) := index_lt alphabet91 k w high

theorem index91_injective (k : ℕ) :
    Function.Injective (fun a : Word91 k × ℕ => index91 k a.1 a.2) :=
  index_injective alphabet91 k

theorem index91_cube (k : ℕ) (w₁ w₂ : Word91 k) (b₁ b₂ : ℕ) (t : ℤ)
    (h : (index91 k w₁ b₁ : ℤ) - (index91 k w₂ b₂ : ℤ) = t ^ 3) : (91 : ℤ) ^ k ∣ t :=
  index_cube alphabet91 k w₁ w₂ b₁ b₂ t h

theorem word91_card (k : ℕ) : Fintype.card (Word91 k) = (14 * 91 ^ 2) ^ k := by
  simp [Digit91]

theorem nine_tenths_certificate : 91 ^ 7 < (14 : ℕ) ^ 12 := by norm_num

end CylinderPacking.CubeDigits
