import CellRings.Height

/-!
The span of outgoing projected bonds gives an explicit choice of height.
All coordinates use an integer scale T, so rational fractional positions
can be handled exactly. The measurement or rounding of such positions is
separate from this implication.
-/
namespace CellRings.Winding
variable {V : Type} {E : V → V → Shift → Prop} {m T : Nat}
variable {D : Int} {f : Shift → Int} {h L U : V → Int}

/-- At every atom x, [L(x),U(x)] encloses all outgoing projections
at scale T. The interval can be chosen independently at each atom. -/
def Span (E : V → V → Shift → Prop) (T : Nat) (D : Int)
    (f : Shift → Int) (h L U : V → Int) :=
  (∀ x, U x - L x ≤ D) ∧
  ∀ {x y s}, E x y s →
    L x ≤ h y - h x + (T:Int)*f s ∧ h y - h x + (T:Int)*f s ≤ U x

/-- For projected bond d from x to y, both d at x and −d at y are in
their respective intervals. Hence 2d + U(y) − U(x) lies in [−D,D].
The Lipschitz parameter is one less than the doubled scale. -/
theorem span_height (sym : Symmetric E) (pos : 0 < T)
    (add : ∀ u v, f (u+v) = f u + f v) (bounds : Span E T D f h L U) :
    Lipschitz E (2*T-1) D f (fun x => 2*h x + U x) := by
  intro x y s edge
  have a := bounds.2 edge
  have b := bounds.2 (sym edge)
  have z := add 0 0
  rw [add_zero] at z
  have neg := add s (-s)
  rw [(undo s s).mpr rfl] at neg
  rw [show f (-s) = -f s by omega, Int.mul_neg] at b
  have dx := bounds.1 x
  have dy := bounds.1 y
  have scale : ((2*T-1 : Nat) : Int) + 1 = 2*(T:Int) := by omega
  rw [scale, Int.mul_assoc]
  dsimp only
  omega

/-- Simultaneously add floor((L+U)/4) at every atom. The new absolute
residual is bounded by ceil(D/2), including the effect of rounding.
No claim of convergence is needed. -/
theorem span_update (sym : Symmetric E) (pos : 0 < T)
    (add : ∀ u v, f (u+v) = f u + f v) (bounds : Span E T D f h L U) :
    Lipschitz E (T-1) ((D+1)/2) f (fun x => h x + (L x + U x)/4) := by
  intro x y s edge
  have a := bounds.2 edge
  have b := bounds.2 (sym edge)
  have z := add 0 0
  rw [add_zero] at z
  have neg := add s (-s)
  rw [(undo s s).mpr rfl] at neg
  rw [show f (-s) = -f s by omega, Int.mul_neg] at b
  have dx := bounds.1 x
  have dy := bounds.1 y
  have scale : ((T-1 : Nat) : Int) + 1 = (T:Int) := by omega
  rw [scale]
  dsimp only
  omega

/-- A user-specified scale T and bound D.  T need not equal m+1. -/
def Cert (E : V → V → Shift → Prop) (m : Nat) (R : Int) (f : Shift → Int) :=
  ∃ (T : Nat) (D : Int) (h : V → Int), 0 < T ∧ 0 ≤ D ∧ (m:Int)*D < R*(T:Int) ∧
    Lipschitz E (T-1) D f h

theorem span_cert (sym : Symmetric E) (pos : 0 < T)
    (nonneg : 0 ≤ D) (margin : (m:Int)*D < 4*(T:Int))
    (add : ∀ u v, f (u+v) = f u + f v) (bounds : Span E T D f h L U) :
    Cert E m 2 f := by
  refine ⟨2*T,D,fun x => 2*h x + U x,by omega,nonneg,by omega,?_⟩
  exact span_height (E:=E) (f:=f) (h:=h) (L:=L) (U:=U) sym pos add bounds

/-- Every admissible projection of a short return lies strictly inside
the target interval (−R,R). -/
theorem cert_projection {R : Int} (cert : Cert E m R f)
    (add : ∀ u v, f (u+v) = f u + f v)
    {x n s} (p : Walk E x x n s) (len : n ≤ m) :
    -R < f s ∧ f s < R := by
  obtain ⟨A,d,h,pos,nonneg,margin,height⟩ := cert
  have b := telescope (E:=E) (f:=f) (m:=A-1) (R:=d) (h:=h) add height p
  have scale : ((A-1 : Nat) : Int) + 1 = (A:Int) := by omega
  rw [scale, Int.neg_mul] at b
  have cmp := Int.mul_le_mul_of_nonneg_right (show (n:Int) ≤ m by omega) nonneg
  have t : 0 ≤ (A:Int) := by omega
  rw [Int.mul_comm R] at margin
  constructor
  · apply Classical.byContradiction
    intro bad
    have k := Int.mul_le_mul_of_nonneg_left (show f s ≤ -R by omega) t
    rw [Int.mul_neg] at k
    omega
  · apply Classical.byContradiction
    intro bad
    have k := Int.mul_le_mul_of_nonneg_left (show R ≤ f s by omega) t
    omega

/-- The six face diagonals suffice. If the sum of the three coordinates
is even, keeping every projected return strictly between −2 and 2
forces all three coordinates to vanish. -/
theorem face_two
    (xy : Cert E m 2 (fun s => s.x+s.y)) (xy' : Cert E m 2 (fun s => s.x-s.y))
    (xz : Cert E m 2 (fun s => s.x+s.z)) (xz' : Cert E m 2 (fun s => s.x-s.z))
    (yz : Cert E m 2 (fun s => s.y+s.z)) (yz' : Cert E m 2 (fun s => s.y-s.z)) :
    Safe E (fun w => (w.x+w.y+w.z)%2=0) m := by
  intro x n s p len even
  change (s.x+s.y+s.z)%2=0 at even
  have sums (u v : Shift) :
      (u+v).x=u.x+v.x ∧ (u+v).y=u.y+v.y ∧ (u+v).z=u.z+v.z :=
    ⟨rfl,rfl,rfl⟩
  have bound {g : Shift → Int} (cert : Cert E m 2 g)
      (add : ∀ u v, g (u+v) = g u + g v) : -2 < g s ∧ g s < 2 := by
    exact cert_projection cert add p len
  have a := bound xy (fun u v => by have eq := sums u v; omega)
  have b := bound xy' (fun u v => by have eq := sums u v; omega)
  have c := bound xz (fun u v => by have eq := sums u v; omega)
  have d := bound xz' (fun u v => by have eq := sums u v; omega)
  have e := bound yz (fun u v => by have eq := sums u v; omega)
  have f := bound yz' (fun u v => by have eq := sums u v; omega)
  have lone {i j : Int} (sum : -2 < i+j ∧ i+j < 2)
      (diff : -2 < i-j ∧ i-j < 2) : i=0 ∨ j=0 := by omega
  have ab := lone a b
  have cd := lone c d
  have ef := lone e f
  exact coord _ _ (show s.x=0 by omega) (show s.y=0 by omega) (show s.z=0 by omega)

end CellRings.Winding
