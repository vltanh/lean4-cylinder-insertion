import CylinderPacking.Multiscale

/-!
Uncompiled draft for the logarithmic correction at the limiting exponent.
The backward schedule, its geometric estimates and the final analytic inversion
are exposed as separate ports. The finite-level premise below gives actual
cylinder-axis packings at every final digit scale, not a limiting mixture
of bounds with scale-dependent constants.
-/
noncomputable section
open Filter
open scoped BigOperators
namespace CylinderPacking.Asymptotic.Multiscale

def endpointBase : ℝ := (91:ℝ)^21 * 14^5
def digitLoss : ℝ := Real.log ((91:ℝ)*14^5) / Real.log 5

/-- k₀ is at most 5; subsequent k's are 5 times the preceding scale plus
a gap between 1 and 5. The final scale is exactly m. -/
structure BackwardSchedule (m : ℕ) where
  L : ℕ
  hL : 0 < L
  k : Fin L → ℕ
  start_pos : 0 < k ⟨0,hL⟩
  start_le : k ⟨0,hL⟩ ≤ 5
  last_eq : k ⟨L-1,by omega⟩ = m
  gap : ∀ (l : ℕ) (hl : l+1<L),
    5*k ⟨l,by omega⟩ + 1 ≤ k ⟨l+1,hl⟩ ∧ k ⟨l+1,hl⟩ ≤ 5*k ⟨l,by omega⟩ + 5

/-- Backward division (m-1)/5, stopping in [1,5], produces these data.
The real lower count follows from 4Σk = 5m−k₀−Σe, e∈[1,5], and
L ≤ 1 + log m/log 5. -/
theorem schedules_with_count (m : ℕ) (hm : 0<m) :
    ∃ s : BackwardSchedule m,
      (1 / ((91:ℝ)*14^5)) * endpointBase^m * (m:ℝ)^(-digitLoss) ≤
      ((91^(21*m-s.L)*14^(4*∑ l, s.k l) : ℕ):ℝ) := by
  sorry

/-- The variable schedule uses the same labels, with previous equal to the
previous entry (zero at the first entry). For gap e, the phase-tail bound is
32γ/91^(3e), hence at most 32γ/91³. The proof uses stable_first at the
first differing digit and the same telescoping count as for fixed schedules.
The constant is uniform over schedules with gaps in [1,5]. -/
theorem schedule_packings :
    ∃ C : ℝ, 0<C ∧ ∀ m : ℕ, 0<m → ∀ s : BackwardSchedule m,
      HasClearance (91^(21*m-s.L)*14^(4*∑ l, s.k l)) (C/(91:ℝ)^(21*m)) := by
  sorry

theorem log_corrected_levels :
    ∃ C : ℝ, 0<C ∧ ∀ m : ℕ, 0<m → ∃ N : ℕ,
      (1/((91:ℝ)*14^5))*endpointBase^m*(m:ℝ)^(-digitLoss) ≤ (N:ℝ) ∧
      HasClearance N (C/(91:ℝ)^(21*m)) := by
  obtain ⟨C,hC,pack⟩ := schedule_packings
  refine ⟨C,hC,?_⟩
  intro m hm
  obtain ⟨s,card⟩ := schedules_with_count m hm
  exact ⟨_,card,pack m hm s⟩

/-- Integer inverse of E^m m^(-D). Choose the least m≥1 for which the
displayed lower count reaches n. Its predecessor bounds E^m by a constant
times n m^D; exponential growth gives m = O(log n). -/
theorem log_corrected_inverse :
    ∃ A : ℝ, 0<A ∧ ∀ᶠ n : ℕ in atTop, ∃ m : ℕ, 0<m ∧
      (n:ℝ) ≤ (1/((91:ℝ)*14^5))*endpointBase^m*(m:ℝ)^(-digitLoss) ∧
      A*(n:ℝ)^(-endpoint)*(Real.log (n:ℝ))^(-(digitLoss*endpoint)) ≤
        1/(91:ℝ)^(21*m) := by
  sorry

theorem radius_endpoint_with_log :
    ∃ a : ℝ, 0<a ∧ ∀ᶠ n : ℕ in atTop,
      a*(n:ℝ)^(-endpoint)*(Real.log (n:ℝ))^(-(digitLoss*endpoint)) ≤ R n := by
  obtain ⟨C,hC,levels⟩ := log_corrected_levels
  obtain ⟨A,hA,invert⟩ := log_corrected_inverse
  refine ⟨C*A/2,by positivity,?_⟩
  filter_upwards [invert,eventually_ge_atTop 3] with n hn hn3
  obtain ⟨m,hm,hcount,hscale⟩ := hn
  obtain ⟨N,hN,hpack⟩ := levels m hm
  have hnN : n ≤ N := by exact_mod_cast (le_trans hcount hN)
  have hR := radius_ge_half_clearance hn3 (by positivity) (truncate hnN hpack)
  calc
    _ = (C/2)*(A*(n:ℝ)^(-endpoint)*(Real.log (n:ℝ))^(-(digitLoss*endpoint))) := by ring
    _ ≤ (C/2)*(1/(91:ℝ)^(21*m)) := mul_le_mul_of_nonneg_left hscale (by positivity)
    _ = (C/(91:ℝ)^(21*m))/2 := by ring
    _ ≤ R n := hR

end CylinderPacking.Asymptotic.Multiscale
