import CellRings.Supercell

/-!
Minimum supercell sizes from the observed return vectors. The input
to each theorem is an equality of sets of displacements, up to sign.
No graph enumeration or measurement takes place in this file.
-/
namespace CellRings.Addresses
open CellRings.Winding

variable {V : Type} {E : V → V → Shift → Prop} {m : Nat} {K : Shift → Prop}

/-- Representatives of precisely the nonzero short return shifts. -/
def Returns (E : V → V → Shift → Prop) (m : Nat) (ws : List Shift) :=
  ∀ s, (∃ x k, Walk E x x k s ∧ k ≤ m ∧ s ≠ 0) ↔ s ∈ ws ∨ -s ∈ ws

/-- An address uses at most n states. Equality must depend exactly on
the difference belonging to K. Unused states are allowed. -/
def Encodes (n : Nat) (K : Shift → Prop) :=
  ∃ p : Shift → Fin n, ∀ u v, p u = p v ↔ K (u + -v)

def Minimum (E : V → V → Shift → Prop) (m n : Nat) :=
  (∃ K, Encodes n K ∧ Safe E K m) ∧
  ∀ {r K}, Encodes r K → Safe E K m → n ≤ r

theorem avoidance {ws : List Shift} (data : Returns E m ws) :
    Safe E K m ↔ ∀ s, s ∈ ws ∨ -s ∈ ws → ¬ K s := by
  constructor
  · intro ok s hs mem
    obtain ⟨x,k,p,len,bad⟩ := (data s).mpr hs
    exact bad (ok p len mem)
  · intro avoid x k s p len mem
    exact Classical.byContradiction fun bad =>
      avoid s ((data s).mp ⟨x,k,p,len,bad⟩) mem

def ex : Shift := ⟨1,0,0⟩
def ey : Shift := ⟨0,1,0⟩
def ez : Shift := ⟨0,0,1⟩
def axes : List Shift := [ex,ey,ez]

/-- The extra five shifts include the three pairwise differences. -/
def expanded : List Shift :=
  axes ++ [⟨0,1,-1⟩, ⟨1,0,-1⟩, ⟨1,0,1⟩, ⟨1,-1,0⟩, ⟨1,1,0⟩]

def even (s : Shift) := (s.x+s.y+s.z)%2 = 0
def sameParity (s : Shift) := (s.x+s.z)%2 = 0 ∧ (s.y+s.z)%2 = 0

theorem one_bit : Encodes 2 even := by
  refine ⟨fun w => ⟨((w.x+w.y+w.z)%2).toNat, by omega⟩, ?_⟩
  intro u v
  rw [Fin.ext_iff]
  change ((u.x+u.y+u.z)%2).toNat = ((v.x+v.y+v.z)%2).toNat ↔
    (u.x + -v.x + (u.y + -v.y) + (u.z + -v.z))%2 = 0
  omega

theorem two_bits : Encodes 4 sameParity := by
  refine ⟨fun w => ⟨(2*((w.x+w.z)%2)+(w.y+w.z)%2).toNat, by omega⟩, ?_⟩
  intro u v
  rw [Fin.ext_iff]
  change (2*((u.x+u.z)%2)+(u.y+u.z)%2).toNat =
    (2*((v.x+v.z)%2)+(v.y+v.z)%2).toNat ↔
    (u.x + -v.x + (u.z + -v.z))%2 = 0 ∧ (u.y + -v.y + (u.z + -v.z))%2 = 0
  omega

private theorem valid {ws : List Shift} (data : Returns E m ws)
    (checked : ∀ w ∈ ws, ¬ K w ∧ ¬ K (-w)) : Safe E K m := by
  apply (avoidance data).mpr
  intro s h
  cases h with
  | inl pos => exact (checked s pos).1
  | inr neg =>
    have eq : - -s = s := by apply coord <;> exact Int.neg_neg _
    exact eq ▸ (checked (-s) neg).2

theorem axes_minimum (data : Returns E m axes) : Minimum E m 2 := by
  constructor
  · refine ⟨even, one_bit, valid data ?_⟩
    intro w hw
    simp [axes] at hw
    rcases hw with h|h|h <;> subst w <;> unfold even <;> decide +kernel
  · intro r H enc safe
    obtain ⟨p,hp⟩ := enc
    have sep : (p ex).val ≠ (p 0).val :=
      fun eq => (avoidance data).mp safe (ex + -0) (by decide +kernel)
        ((hp ex 0).mp (Fin.ext eq))
    have h₁ := (p ex).isLt
    have h₂ := (p 0).isLt
    omega

/-- 0, e₁, e₂, e₃ require distinct states because all six differences
are forbidden. Conversely the two parity bits separate every return. -/
theorem expanded_minimum (data : Returns E m expanded) : Minimum E m 4 := by
  constructor
  · refine ⟨sameParity, two_bits, valid data ?_⟩
    intro w hw
    simp [expanded, axes] at hw
    rcases hw with h|h|h|h|h|h|h|h <;> subst w <;> unfold sameParity <;> decide +kernel
  · intro r H enc safe
    obtain ⟨p,hp⟩ := enc
    have sep (u v : Shift) (h : u + -v ∈ expanded) : (p u).val ≠ (p v).val :=
      fun eq => (avoidance data).mp safe _ (.inl h) ((hp u v).mp (Fin.ext eq))
    have ox := sep ex 0 (by decide +kernel)
    have oy := sep ey 0 (by decide +kernel)
    have oz := sep ez 0 (by decide +kernel)
    have xy := sep ex ey (by decide +kernel)
    have xz := sep ex ez (by decide +kernel)
    have yz := sep ey ez (by decide +kernel)
    have h₀ := (p 0).isLt
    have h₁ := (p ex).isLt
    have h₂ := (p ey).isLt
    have h₃ := (p ez).isLt
    omega

end CellRings.Addresses
