import CellRings.Span
import CellRings.Addresses

/-!
A graph certificate for silicon frame 2490.

The label and thirteen integer heights are attached to each site.
The constructor for a bond demands all thirteen edge inequalities.
The graph contains exactly the listed bonds and their reversals.
The script frame2490.py emits the concrete list and six witness walks.
-/
namespace CellRings.Frame
open CellRings.Winding CellRings.Addresses

structure Site where
  label : Nat
  x : Int
  y : Int
  z : Int
  ppp : Int
  ppm : Int
  pmp : Int
  pmm : Int
  xy : Int
  xmy : Int
  xz : Int
  xmz : Int
  yz : Int
  ymz : Int

abbrev Within (t b : Int) := -b ≤ t ∧ t ≤ b

abbrev Checked (u v : Site) (s : Shift) :=
  Within (v.x - u.x + 65536*(s.x)) 4582 ∧
  Within (v.y - u.y + 65536*(s.y)) 4582 ∧
  Within (v.z - u.z + 65536*(s.z)) 4582 ∧
  Within (v.ppp - u.ppp + 65536*(s.x+s.y+s.z)) 7917 ∧
  Within (v.ppm - u.ppm + 65536*(s.x+s.y-s.z)) 7917 ∧
  Within (v.pmp - u.pmp + 65536*(s.x-s.y+s.z)) 7917 ∧
  Within (v.pmm - u.pmm + 65536*(s.x-s.y-s.z)) 7917 ∧
  Within (v.xy - u.xy + 65536*(s.x+s.y)) 6414 ∧
  Within (v.xmy - u.xmy + 65536*(s.x-s.y)) 6414 ∧
  Within (v.xz - u.xz + 65536*(s.x+s.z)) 6414 ∧
  Within (v.xmz - u.xmz + 65536*(s.x-s.z)) 6414 ∧
  Within (v.yz - u.yz + 65536*(s.y+s.z)) 6414 ∧
  Within (v.ymz - u.ymz + 65536*(s.y-s.z)) 6414

structure Bond where
  u : Site
  v : Site
  s : Shift
  checked : Checked u v s

inductive Edge (rows : List Bond) : Site → Site → Shift → Prop
| fwd (b : Bond) : b ∈ rows → Edge rows b.u b.v b.s
| rev (b : Bond) : b ∈ rows → Edge rows b.v b.u (-b.s)

variable {rows : List Bond}

private theorem project (f : Shift → Int) (h : Site → Int) (D R : Int) (m : Nat)
    (pos : 0 ≤ D) (margin : (m:Int)*D < R*65536) (neg : ∀ s, f (-s) = -f s)
    (ok : ∀ b : Bond, Within (h b.v - h b.u + 65536*f b.s) D) :
    Cert (Edge rows) m R f := by
  refine ⟨65536,D,h,by decide, pos, margin, ?_⟩
  intro x y s e
  change Within (h y - h x + 65536*f s) D
  cases e with
  | fwd b _ => exact ok b
  | rev b _ =>
    have bound := ok b
    rw [neg, Int.mul_neg]
    unfold Within at *
    omega

private theorem negs (s : Shift) :
    (-s).x = -s.x ∧ (-s).y = -s.y ∧ (-s).z = -s.z := ⟨rfl,rfl,rfl⟩

private theorem sums (u v : Shift) :
    (u+v).x = u.x+v.x ∧ (u+v).y = u.y+v.y ∧ (u+v).z = u.z+v.z := ⟨rfl,rfl,rfl⟩

private theorem cert_x {m : Nat} {R : Int} (margin : (m:Int)*4582 < R*65536) :
    Cert (Edge rows) m R (fun s => s.x) := by
  refine project _ Site.x 4582 R m (by decide) margin ?_ (fun b => b.checked.1)
  intro s
  have n := negs s
  change (-s).x = -(s.x)
  omega

private theorem cert_y {m : Nat} {R : Int} (margin : (m:Int)*4582 < R*65536) :
    Cert (Edge rows) m R (fun s => s.y) := by
  refine project _ Site.y 4582 R m (by decide) margin ?_ (fun b => b.checked.2.1)
  intro s
  have n := negs s
  change (-s).y = -(s.y)
  omega

private theorem cert_z {m : Nat} {R : Int} (margin : (m:Int)*4582 < R*65536) :
    Cert (Edge rows) m R (fun s => s.z) := by
  refine project _ Site.z 4582 R m (by decide) margin ?_ (fun b => b.checked.2.2.1)
  intro s
  have n := negs s
  change (-s).z = -(s.z)
  omega

private theorem cert_ppp {m : Nat} {R : Int} (margin : (m:Int)*7917 < R*65536) :
    Cert (Edge rows) m R (fun s => s.x+s.y+s.z) := by
  refine project _ Site.ppp 7917 R m (by decide) margin ?_ (fun b => b.checked.2.2.2.1)
  intro s
  have n := negs s
  change (-s).x+(-s).y+(-s).z = -(s.x+s.y+s.z)
  omega

private theorem cert_ppm {m : Nat} {R : Int} (margin : (m:Int)*7917 < R*65536) :
    Cert (Edge rows) m R (fun s => s.x+s.y-s.z) := by
  refine project _ Site.ppm 7917 R m (by decide) margin ?_ (fun b => b.checked.2.2.2.2.1)
  intro s
  have n := negs s
  change (-s).x+(-s).y-(-s).z = -(s.x+s.y-s.z)
  omega

private theorem cert_pmp {m : Nat} {R : Int} (margin : (m:Int)*7917 < R*65536) :
    Cert (Edge rows) m R (fun s => s.x-s.y+s.z) := by
  refine project _ Site.pmp 7917 R m (by decide) margin ?_ (fun b => b.checked.2.2.2.2.2.1)
  intro s
  have n := negs s
  change (-s).x-(-s).y+(-s).z = -(s.x-s.y+s.z)
  omega

private theorem cert_pmm {m : Nat} {R : Int} (margin : (m:Int)*7917 < R*65536) :
    Cert (Edge rows) m R (fun s => s.x-s.y-s.z) := by
  refine project _ Site.pmm 7917 R m (by decide) margin ?_ (fun b => b.checked.2.2.2.2.2.2.1)
  intro s
  have n := negs s
  change (-s).x-(-s).y-(-s).z = -(s.x-s.y-s.z)
  omega

private theorem cert_xy {m : Nat} {R : Int} (margin : (m:Int)*6414 < R*65536) :
    Cert (Edge rows) m R (fun s => s.x+s.y) := by
  refine project _ Site.xy 6414 R m (by decide) margin ?_ (fun b => b.checked.2.2.2.2.2.2.2.1)
  intro s
  have n := negs s
  change (-s).x+(-s).y = -(s.x+s.y)
  omega

private theorem cert_xmy {m : Nat} {R : Int} (margin : (m:Int)*6414 < R*65536) :
    Cert (Edge rows) m R (fun s => s.x-s.y) := by
  refine project _ Site.xmy 6414 R m (by decide) margin ?_ (fun b => b.checked.2.2.2.2.2.2.2.2.1)
  intro s
  have n := negs s
  change (-s).x-(-s).y = -(s.x-s.y)
  omega

private theorem cert_xz {m : Nat} {R : Int} (margin : (m:Int)*6414 < R*65536) :
    Cert (Edge rows) m R (fun s => s.x+s.z) := by
  refine project _ Site.xz 6414 R m (by decide) margin ?_ (fun b => b.checked.2.2.2.2.2.2.2.2.2.1)
  intro s
  have n := negs s
  change (-s).x+(-s).z = -(s.x+s.z)
  omega

private theorem cert_xmz {m : Nat} {R : Int} (margin : (m:Int)*6414 < R*65536) :
    Cert (Edge rows) m R (fun s => s.x-s.z) := by
  refine project _ Site.xmz 6414 R m (by decide) margin ?_ (fun b => b.checked.2.2.2.2.2.2.2.2.2.2.1)
  intro s
  have n := negs s
  change (-s).x-(-s).z = -(s.x-s.z)
  omega

private theorem cert_yz {m : Nat} {R : Int} (margin : (m:Int)*6414 < R*65536) :
    Cert (Edge rows) m R (fun s => s.y+s.z) := by
  refine project _ Site.yz 6414 R m (by decide) margin ?_ (fun b => b.checked.2.2.2.2.2.2.2.2.2.2.2.1)
  intro s
  have n := negs s
  change (-s).y+(-s).z = -(s.y+s.z)
  omega

private theorem cert_ymz {m : Nat} {R : Int} (margin : (m:Int)*6414 < R*65536) :
    Cert (Edge rows) m R (fun s => s.y-s.z) := by
  refine project _ Site.ymz 6414 R m (by decide) margin ?_ (fun b => b.checked.2.2.2.2.2.2.2.2.2.2.2.2)
  intro s
  have n := negs s
  change (-s).y-(-s).z = -(s.y-s.z)
  omega

/-- Three axis bounds give a unique image through fourteen steps. -/
theorem safe14 (rows : List Bond) : Safe (Edge rows) (fun _ => True) 14 := by
  intro u n s path len _
  have x := cert_projection (cert_x (rows:=rows) (m:=14) (R:=1) (by decide))
    (fun u v => by have eq := sums u v; omega) path len
  have y := cert_projection (cert_y (rows:=rows) (m:=14) (R:=1) (by decide))
    (fun u v => by have eq := sums u v; omega) path len
  have z := cert_projection (cert_z (rows:=rows) (m:=14) (R:=1) (by decide))
    (fun u v => by have eq := sums u v; omega) path len
  exact coord _ _ (show s.x=0 by omega) (show s.y=0 by omega) (show s.z=0 by omega)

/-- The face-diagonal bounds suffice through twenty. -/
theorem safe20 (rows : List Bond) : Safe (Edge rows) even 20 :=
  face_two (E:=Edge rows) (m:=20)
    (cert_xy (by decide))
    (cert_xmy (by decide))
    (cert_xz (by decide))
    (cert_xmz (by decide))
    (cert_yz (by decide))
    (cert_ymz (by decide))

/-- Axis projections force all coordinates into {−1,0,1}. If their
parities agree, the only nonzero case has three odd coordinates and
hence body-diagonal projection of magnitude three in some direction. -/
theorem safe21 (rows : List Bond) : Safe (Edge rows) sameParity 21 := by
  intro u n s path len even
  have x := cert_projection (cert_x (rows:=rows) (m:=21) (R:=2) (by decide))
    (fun u v => by have eq := sums u v; omega) path len
  have y := cert_projection (cert_y (rows:=rows) (m:=21) (R:=2) (by decide))
    (fun u v => by have eq := sums u v; omega) path len
  have z := cert_projection (cert_z (rows:=rows) (m:=21) (R:=2) (by decide))
    (fun u v => by have eq := sums u v; omega) path len
  have ppp := cert_projection (cert_ppp (rows:=rows) (m:=21) (R:=3) (by decide))
    (fun u v => by have eq := sums u v; omega) path len
  have ppm := cert_projection (cert_ppm (rows:=rows) (m:=21) (R:=3) (by decide))
    (fun u v => by have eq := sums u v; omega) path len
  have pmp := cert_projection (cert_pmp (rows:=rows) (m:=21) (R:=3) (by decide))
    (fun u v => by have eq := sums u v; omega) path len
  have pmm := cert_projection (cert_pmm (rows:=rows) (m:=21) (R:=3) (by decide))
    (fun u v => by have eq := sums u v; omega) path len
  unfold sameParity at even
  have hx : s.x = -1 ∨ s.x = 0 ∨ s.x = 1 := by omega
  have hy : s.y = -1 ∨ s.y = 0 ∨ s.y = 1 := by omega
  have hz : s.z = -1 ∨ s.z = 0 ∨ s.z = 1 := by omega
  exact coord _ _ (show s.x=0 by omega) (show s.y=0 by omega) (show s.z=0 by omega)

/-- One concrete return ending at the prescribed shift. -/
def Hit (rows : List Bond) (m : Nat) (w : Shift) :=
  ∃ u k, Walk (Edge rows) u u k w ∧ k ≤ m

private theorem excludes {m n : Nat} {K : Shift → Prop} {w : Shift}
    (safe : Safe (Edge rows) K m) (hit : Hit rows n w) (len : n ≤ m)
    (nz : w ≠ 0) : ¬ K w := by
  obtain ⟨u,k,p,short⟩ := hit
  exact fun mem => nz (safe p (Nat.le_trans short len) mem)

/-- One 15-step axial return forces a second state. By length 21
the observed axes and pairwise differences force four states.
No completeness assumption about the enumeration of returns is needed. -/
theorem minima (hx : Hit rows 15 ex) (hy : Hit rows 21 ey) (hz : Hit rows 21 ez)
    (hxy : Hit rows 21 (ex + -ey)) (hxz : Hit rows 21 (ex + -ez))
    (hyz : Hit rows 21 (ey + -ez)) :
    (∀ m, m ≤ 14 → Minimum (Edge rows) m 1) ∧
    (∀ m, 15 ≤ m → m ≤ 20 → Minimum (Edge rows) m 2) ∧
    Minimum (Edge rows) 21 4 := by
  constructor
  · intro m hm
    constructor
    · refine ⟨fun _ => True, ⟨fun _ => 0, fun _ _ => by simp⟩, ?_⟩
      intro u n s p len _
      exact safe14 rows p (Nat.le_trans len hm) trivial
    · intro r K enc _
      obtain ⟨p,_⟩ := enc
      have pos := (p 0).isLt
      omega
  constructor
  · intro m low high
    constructor
    · refine ⟨even, one_bit, ?_⟩
      intro u n s p len mem
      exact safe20 rows p (Nat.le_trans len high) mem
    · intro r K enc safe
      obtain ⟨p,hp⟩ := enc
      have off := excludes (K:=K) (m:=m) (rows:=rows) safe hx low (by decide +kernel)
      have sep : (p ex).val ≠ (p 0).val :=
        fun eq => off ((hp ex 0).mp (Fin.ext eq))
      have h₀ := (p 0).isLt
      have h₁ := (p ex).isLt
      omega
  · refine ⟨⟨sameParity, two_bits, safe21 rows⟩, ?_⟩
    intro r K enc safe
    obtain ⟨p,hp⟩ := enc
    have sep (u v : Shift) {n : Nat} (hit : Hit rows n (u + -v)) (len : n ≤ 21)
        (nz : u + -v ≠ 0) : (p u).val ≠ (p v).val :=
      fun eq => excludes (K:=K) (m:=21) (rows:=rows) safe hit len nz
        ((hp u v).mp (Fin.ext eq))
    have ox := sep ex 0 hx (by decide) (by decide +kernel)
    have oy := sep ey 0 hy (by decide) (by decide +kernel)
    have oz := sep ez 0 hz (by decide) (by decide +kernel)
    have xy := sep ex ey hxy (by decide) (by decide +kernel)
    have xz := sep ex ez hxz (by decide) (by decide +kernel)
    have yz := sep ey ez hyz (by decide) (by decide +kernel)
    have h₀ := (p 0).isLt
    have h₁ := (p ex).isLt
    have h₂ := (p ey).isLt
    have h₃ := (p ez).isLt
    omega

end CellRings.Frame
