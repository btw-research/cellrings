import CellRings.Supercell

/-! A sufficient certificate for finite repeats, checked on single edges. -/
namespace CellRings.Winding
variable {V : Type} {E : V → V → Shift → Prop}
variable {x y : V} {m n : Nat} {s : Shift}

/-- A projected cell coordinate changes by at most R per edge, after
recentring each vertex with its integer potential h. -/
def Lipschitz (E : V → V → Shift → Prop) (m : Nat) (R : Int)
    (f : Shift → Int) (h : V → Int) :=
  ∀ {x y s}, E x y s →
    -R ≤ h y - h x + (m+1:Int)*f s ∧
    h y - h x + (m+1:Int)*f s ≤ R

theorem telescope {R : Int} {h : V → Int} {f : Shift → Int}
    (add : ∀ u v, f (u+v) = f u + f v) (bound : Lipschitz E m R f h)
    (p : Walk E x y n s) :
    -(n:Int)*R ≤ h y - h x + (m+1:Int)*f s ∧
    h y - h x + (m+1:Int)*f s ≤ (n:Int)*R := by
  induction p with
  | nil x =>
    have z := add 0 0
    rw [add_zero] at z
    have fz : f 0 = 0 := by omega
    simp [fz]
  | @cons x y z r w k edge _ ih =>
    have b := bound edge
    rw [add, Int.mul_add, show ((k+1 : Nat) : Int) = (k:Int)+1 by omega,
        Int.neg_mul, Int.add_mul (k:Int) 1 R, Int.one_mul]
    rw [Int.neg_mul] at ih
    omega

theorem short_height {h : V → Int} {f : Shift → Int} {R : Int}
    (pos : 0 < R) (add : ∀ u v, f (u+v) = f u + f v)
    (bound : Lipschitz E m R f h) (p : Walk E x x n s) (len : n ≤ m) :
    -R < f s ∧ f s < R := by
  have b := telescope (E:=E) (f:=f) (m:=m) (h:=h) (R:=R) add bound p
  have u := Int.mul_lt_mul_of_pos_right (show (n:Int) < (m+1:Int) by omega) pos
  have k : 0 < (m+1:Int) := by omega
  rw [Int.neg_mul] at b
  constructor
  · apply Classical.byContradiction
    intro bad
    have a := Int.mul_le_mul_of_nonneg_left
      (show f s ≤ -R by omega) (Int.le_of_lt k)
    rw [Int.mul_neg] at a
    omega
  · apply Classical.byContradiction
    intro bad
    have a := Int.mul_le_mul_of_nonneg_left
      (show R ≤ f s by omega) (Int.le_of_lt k)
    omega

/-- Three potentials, with one unit allowed on each edge. -/
theorem height_one {i j k : V → Int}
    (a : Lipschitz E m 1 Shift.x i)
    (b : Lipschitz E m 1 Shift.y j)
    (c : Lipschitz E m 1 Shift.z k) : Safe E (fun _ => True) m := by
  intro x n s p len _
  have ax := short_height (E:=E) (m:=m) (h:=i) (f:=Shift.x) (R:=1)
    (by decide) (fun _ _ => rfl) a p len
  have ay := short_height (E:=E) (m:=m) (h:=j) (f:=Shift.y) (R:=1)
    (by decide) (fun _ _ => rfl) b p len
  have az := short_height (E:=E) (m:=m) (h:=k) (f:=Shift.z) (R:=1)
    (by decide) (fun _ _ => rfl) c p len
  exact coord _ _ (show s.x=0 by omega) (show s.y=0 by omega) (show s.z=0 by omega)

/-- Three independent body diagonals suffice in the double cover.
The program verifies a fourth as well. -/
theorem height_two {i j k : V → Int}
    (a : Lipschitz E m 2 (fun w => w.x+w.y+w.z) i)
    (b : Lipschitz E m 2 (fun w => w.x+w.y-w.z) j)
    (c : Lipschitz E m 2 (fun w => w.x-w.y+w.z) k) :
    Safe E (fun w => (w.x+w.y+w.z)%2=0) m := by
  intro x n s p len even
  change (s.x+s.y+s.z)%2=0 at even
  have sums (u v : Shift) :
      (u+v).x=u.x+v.x ∧ (u+v).y=u.y+v.y ∧ (u+v).z=u.z+v.z :=
    ⟨rfl,rfl,rfl⟩
  have ax := short_height (E:=E) (m:=m) (h:=i) (R:=2)
    (f:=fun w => w.x+w.y+w.z) (by decide)
    (fun u v => by dsimp only; have eq := sums u v; omega) a p len
  have ay := short_height (E:=E) (m:=m) (h:=j) (R:=2)
    (f:=fun w => w.x+w.y-w.z) (by decide)
    (fun u v => by dsimp only; have eq := sums u v; omega) b p len
  have az := short_height (E:=E) (m:=m) (h:=k) (R:=2)
    (f:=fun w => w.x-w.y+w.z) (by decide)
    (fun u v => by dsimp only; have eq := sums u v; omega) c p len
  dsimp only at ax ay az
  exact coord _ _ (show s.x=0 by omega) (show s.y=0 by omega) (show s.z=0 by omega)

end CellRings.Winding
