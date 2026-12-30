import Std

/-!
Exact winding lengths. Vertices are labels. A walk records the displacement
from its first image to its last. The graph relation allows parallel images
and self-images. No distance matrix or shortest-path algorithm is assumed.
-/
namespace CellRings.Winding
structure Shift where
  x : Int
  y : Int
  z : Int
  deriving DecidableEq
instance : Zero Shift := ⟨⟨0,0,0⟩⟩
instance : Neg Shift := ⟨fun v => ⟨-v.x,-v.y,-v.z⟩⟩
instance : Add Shift := ⟨fun v w => ⟨v.x+w.x,v.y+w.y,v.z+w.z⟩⟩

theorem coord (x y : Shift) (a : x.x=y.x) (b : x.y=y.y) (c : x.z=y.z) :
    x = y := by
  cases x; cases y; simp_all

theorem add_assoc (a b c : Shift) : (a+b)+c = a+(b+c) := by
  apply coord <;> exact Int.add_assoc _ _ _

@[simp] theorem add_zero (x : Shift) : x + 0 = x := by
  apply coord <;> exact Int.add_zero _

theorem undo (x y : Shift) : x + -y = 0 ↔ x = y := by
  have z (i j : Int) : i + -j = 0 ↔ i=j := by omega
  constructor
  · intro h
    exact coord x y ((z x.x y.x).mp (congrArg Shift.x h))
      ((z x.y y.y).mp (congrArg Shift.y h)) ((z x.z y.z).mp (congrArg Shift.z h))
  · intro h
    subst y
    exact coord _ _ ((z x.x x.x).mpr rfl) ((z x.y x.y).mpr rfl) ((z x.z x.z).mpr rfl)

theorem neg_add (x y : Shift) : -(x+y) = -y + -x := by
  have e (i j : Int) : -(i+j)= -j + -i := by omega
  exact coord _ _ (e x.x y.x) (e x.y y.y) (e x.z y.z)

variable {V : Type} {E : V → V → Shift → Prop}

inductive Walk (R : V → V → Shift → Prop) : V → V → Nat → Shift → Prop
| nil (x : V) : Walk R x x 0 0
| cons {x y z : V} {t u : Shift} {k : Nat} :
    R x y t → Walk R y z k u → Walk R x z (k+1) (t+u)

def Symmetric (R : V → V → Shift → Prop) :=
    ∀ {x y t}, R x y t → R y x (-t)

/-- No label-closed walk with length strictly below g changes image. -/
def Before (R : V → V → Shift → Prop) (g : Nat) :=
  ∀ {x k t}, Walk R x x k t → k < g → t = 0

variable {x y z : V} {a b c g n : Nat} {s t u : Shift}

theorem link (p : Walk E x y a s) (q : Walk E y z b t) :
    Walk E x z (a+b) (s+t) := by
  induction p with
  | nil =>
    have h : (0:Shift)+t=t := by
      apply coord <;> exact Int.zero_add _
    simpa [h] using q
  | @cons x y z r w k edge _ ih =>
    rw [show k+1+b=k+b+1 by omega,add_assoc]
    exact Walk.cons edge (ih q)

theorem single (p : E x y s) : Walk E x y 1 s := by
  simpa using Walk.cons p (Walk.nil y)

theorem reverse (sym : Symmetric E) (p : Walk E x y a s) :
    Walk E y x a (-s) := by
  induction p with
  | nil x => exact Walk.nil x
  | cons edge _ ih =>
    rw [neg_add]
    exact link ih (single (sym edge))

/-- Paths sharing endpoints must arrive in the same image when their
combined length falls below the first winding. -/
theorem arrive (sym : Symmetric E) (low : Before E g)
    (p : Walk E x y a s) (q : Walk E x y b t) (short : a+b<g) :
    s=t :=
  (undo _ _).mp (low (link p (reverse sym q)) short)

/-- At the first winding, the minor arc (a ≤ b) is a shortest path
between the endpoint labels. The other arc may be longer. -/
theorem shortest (sym : Symmetric E) (low : Before E g)
    (p : Walk E x y a s) (q : Walk E x y b t) (diff : s ≠ t)
    (whole : a+b=g) (minor : a≤b) (other : Walk E x y c u) : a≤c := by
  apply Nat.le_of_not_gt
  intro h
  have r := arrive (E:=E) (g:=g) sym low p other (by omega)
  have w := arrive (E:=E) (g:=g) sym low q other (by omega)
  exact diff (r.trans w.symm)

/-- Below the terminal breadth-first layer no path requires a second
displacement tag. -/
theorem layer (sym : Symmetric E) (low : Before E g)
    (p : Walk E x y a s) (q : Walk E x y a t) (early : 2*a<g) :
    s=t := arrive (E:=E) (g:=g) sym low p q (by omega)

/-- A shorter label path preserves the displacement of the minor arc
when the length is at most g rounded up to the next odd integer. -/
theorem shortcut (sym : Symmetric E) (low : Before E g)
    (p : Walk E x y a s) (q : Walk E x y b t) (short : b<a)
    (minor : 2*a≤n) (size : n≤2*(g/2)+1) : s=t :=
  arrive (E:=E) (g:=g) sym low p q (by omega)

/-- Checking a minor arc in the lift is then equivalent to checking it
after forgetting images. -/
theorem distances (sym : Symmetric E) (low : Before E g)
    (p : Walk E x y a s) (minor : 2*a≤n) (size : n≤2*(g/2)+1) :
    (∀ {c}, Walk E x y c s → a≤c) ↔
    (∀ {c t}, Walk E x y c t → a≤c) := by
  constructor
  · intro full c t h
    by_cases small : c<a
    · have eq := shortcut (E:=E) (g:=g) sym low p h small minor size
      subst t
      exact full h
    omega
  · exact fun h _ q => h q

/-- At the first odd length, a horizontal edge between different images
forces the incoming branch to be geodesic. -/
theorem middle_edge (sym : Symmetric E) (low : Before E (2*a+1))
    (p : Walk E x y a s) (q : Walk E x z a t) (closing : E z y u)
    (diff : s≠t+u) {v : Shift} (other : Walk E x y c v) : a≤c :=
  shortest (E:=E) (g:=2*a+1) sym low p (link q (single closing)) diff (by omega) (by omega) other

end CellRings.Winding
