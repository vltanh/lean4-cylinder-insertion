module

public import CylinderInsertion.ExactModel
import Mathlib.Tactic

@[expose] public section

namespace CylinderInsertion

/-- A cover whose cells admit at most one member of any separated family. Every
separated pair in distinct cells must give a permitted edge. -/
theorem injective_assignment_of_cover {α : Type*} {ι : Type*} {V : Type*}
    (separated : α → α → Prop) (cell : V → Set α) (edge : V → V → Prop)
    (family : ι → α) (hfamily : Pairwise (fun i j => separated (family i) (family j)))
    (covers : ∀ i, ∃ v, family i ∈ cell v)
    (self : ∀ v x y, x ∈ cell v → y ∈ cell v → ¬ separated x y)
    (valid : ∀ v w x y, v ≠ w → x ∈ cell v → y ∈ cell w → separated x y → edge v w) :
    ∃ assign : ι → V, Function.Injective assign ∧
      Pairwise (fun i j => edge (assign i) (assign j)) := by
  choose assign hassign using covers
  have hinj : Function.Injective assign := by
    intro i j hij
    by_contra hne
    exact self (assign i) _ _ (hassign i) (hij ▸ hassign j) (hfamily hne)
  refine ⟨assign, hinj, ?_⟩
  intro i j hne
  exact valid _ _ _ _ (fun h => hne (hinj h)) (hassign _) (hassign _) (hfamily hne)

/-- A coloring that separates the endpoints of every edge bounds the size of
an injectively assigned clique by its palette. -/
theorem card_le_of_colored_cover {α : Type*} {ι : Type*} {V : Type*} {C : Type*}
    [Fintype ι] [Fintype C]
    (separated : α → α → Prop) (cell : V → Set α) (edge : V → V → Prop)
    (family : ι → α) (hfamily : Pairwise (fun i j => separated (family i) (family j)))
    (covers : ∀ i, ∃ v, family i ∈ cell v)
    (self : ∀ v x y, x ∈ cell v → y ∈ cell v → ¬ separated x y)
    (valid : ∀ v w x y, v ≠ w → x ∈ cell v → y ∈ cell w → separated x y → edge v w)
    (color : V → C) (proper : ∀ v w, edge v w → color v ≠ color w) :
    Fintype.card ι ≤ Fintype.card C := by
  obtain ⟨assign, _, hadj⟩ := injective_assignment_of_cover separated cell edge family hfamily covers self valid
  apply Fintype.card_le_of_injective (color ∘ assign)
  intro i j h
  by_contra hne
  exact proper _ _ (hadj hne) h

/-- Bisection with a common endpoint covers the closed interval. -/
theorem closed_halves_cover {lo hi midpoint : ℝ} (hl : lo ≤ midpoint) (hr : midpoint ≤ hi) :
    Set.Icc lo midpoint ∪ Set.Icc midpoint hi = Set.Icc lo hi := by
  ext x
  simp only [Set.mem_union, Set.mem_Icc]
  constructor
  · rintro (⟨hx, hx'⟩ | ⟨hx, hx'⟩)
    · exact ⟨hx, hx'.trans hr⟩
    · exact ⟨hl.trans hx, hx'⟩
  · rintro ⟨hx, hx'⟩
    exact (le_total x midpoint).elim (fun h => Or.inl ⟨hx, h⟩) fun h => Or.inr ⟨h, hx'⟩

/-- The clauses of a sequential counter step specify its Boolean equivalence. -/
theorem counter_step_clauses (a b x y : Prop) :
    ((¬ y ∨ a ∨ x) ∧ (¬ y ∨ a ∨ b) ∧ (¬ a ∨ y) ∧ (¬ x ∨ ¬ b ∨ y)) ↔
      (y ↔ a ∨ (x ∧ b)) := by
  tauto

def selectedCount (select : ℕ → Bool) : ℕ → ℕ
  | 0 => 0
  | n+1 => selectedCount select n + if select n then 1 else 0

/-- The sequential recurrence describes the cardinality of a selection prefix. -/
theorem counter_step_cardinality (select : ℕ → Bool) (n k : ℕ) :
    k ≤ selectedCount select (n+1) ↔
      k ≤ selectedCount select n ∨ (select n = true ∧ k - 1 ≤ selectedCount select n) := by
  cases h : select n <;> simp [selectedCount, h]
  omega

theorem counter_impossible (select : ℕ → Bool) (n : ℕ) : selectedCount select n ≤ n := by
  induction n with
  | zero => simp [selectedCount]
  | succ n ih =>
    cases h : select n <;> simp [selectedCount, h] <;> omega

end CylinderInsertion
