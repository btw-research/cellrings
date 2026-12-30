import CellRings.Winding

/-! What is lost when a periodic graph is given to a finite graph program?

K is the predicate on translations sent to zero by the chosen repeat
lattice. The meeting test does not require algebraic axioms about K.
-/
namespace CellRings.Winding
variable {V : Type} {E : V → V → Shift → Prop}
variable {x z : V} {a b n : Nat} {u : Shift}

theorem cut (p : Walk E x z n u) (len : n ≤ a + b) :
    ∃ y i j s t, Walk E x y i s ∧ Walk E y z j t ∧
      i ≤ a ∧ j ≤ b ∧ i+j = n ∧ s+t = u := by
  induction p generalizing a with
  | nil x => exact ⟨x, 0, 0, 0, 0, .nil x, .nil x, Nat.zero_le _,
      Nat.zero_le _, rfl, rfl⟩
  | @cons x y z r w k edge tail ih =>
    cases a with
    | zero =>
      have h (v : Shift) : (0:Shift) + v = v := by
        apply coord <;> exact Int.zero_add _
      exact ⟨x, 0, k+1, 0, r+w, .nil x, .cons edge tail, Nat.le_refl _,
             by omega, by omega, h _⟩
    | succ d =>
      obtain ⟨v,i,j,s,t,first,last,hi,hj,whole,shift⟩ := ih (a:=d) (by omega)
      exact ⟨v, i+1, j, r+s, t, .cons edge first, last, by omega, hj,
             by omega, by rw [add_assoc, shift]⟩

def Safe (E : V → V → Shift → Prop) (K : Shift → Prop) (m : Nat) :=
  ∀ {x n u}, Walk E x x n u → n ≤ m → K u → u = 0

def Separate (E : V → V → Shift → Prop) (K : Shift → Prop) (a b : Nat) :=
  ∀ {x y i j s t}, Walk E x y i s → Walk E x y j t →
      i ≤ a → j ≤ b → K (s + -t) → s = t

/-- Two different radii work too. Truncating to floor on both sides
would miss the last odd layer. -/
theorem split_test (sym : Symmetric E) (K : Shift → Prop) (a b : Nat) :
    Safe E K (a+b) ↔ Separate E K a b := by
  constructor
  · intro safe x y i j s t p q hi hj mem
    exact (undo _ _).mp (safe (link p (reverse sym q)) (by omega) mem)
  · intro sep x n u p len mem
    obtain ⟨y,i,j,s,t,first,last,hi,hj,_,shift⟩ := cut p len
    have hh : - -t = t := by
      apply coord <;> exact Int.neg_neg _
    have h := sep first (reverse sym last) hi hj (by rw [hh,shift]; exact mem)
    rw [← shift, h]
    have neg := (undo (-t) (-t)).mpr rfl
    rwa [hh] at neg

theorem half_test (sym : Symmetric E) (K : Shift → Prop) (m : Nat) :
    Safe E K m ↔ Separate E K (m/2) (m - m/2) := by
  have h := split_test (E:=E) sym K (m/2) (m - m/2)
  rwa [show m/2+(m-m/2) = m by omega] at h

/-- For every minor arc the geodesic test gives the same answer after
identifying images. -/
theorem fold_distances {y : V} {s : Shift} {K : Shift → Prop}
    (sym : Symmetric E) (safe : Safe E K n) (zero : K 0)
    (p : Walk E x y a s) (minor : 2*a ≤ n) :
    (∀ {j}, Walk E x y j s → a ≤ j) ↔
    (∀ {j t}, Walk E x y j t → K (s + -t) → a ≤ j) := by
  constructor
  · intro full j t q mem
    by_cases short : j < a
    · have eq := (undo _ _).mp (safe (link p (reverse sym q)) (by omega) mem)
      subst t
      exact full q
    omega
  · intro folded j q
    exact folded q (by rw [(undo s s).mpr rfl]; exact zero)

end CellRings.Winding
