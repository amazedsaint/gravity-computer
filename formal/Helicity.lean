import Std

/- Conditional algebra of the two-helicity vertex. The angular and
   polarization conventions and the input coefficient table are specified
   in docs/Helicity.md. No field equation is assumed or solved here. -/
namespace Helicity

section
variable {R : Type} [Lean.Grind.CommRing R]

def line (q x : R) := (x,q*x)
def scale (b : R) (x : R × R) := (b*x.1,b*x.2)
def join (x y : R × R) := (x.1+y.1,x.2+y.2)
def starPair (c : R → R) (x : R × R) := (c x.1,c x.2)

-- Mixed words 13, 23, 14, 24 in that order have imaginary parts
-- -336,+336,+336,-336 after multiplying the first row by 65536.
def cross (i : R) (x y z w : R × R) :=
  -527*(x.2*y.1+x.1*y.2)*(z.2*w.1+z.1*w.2) +
    336*i*(x.1*y.2-x.2*y.1)*(z.2*w.1-z.1*w.2)

-- Signed legs. The last two pairs have already been conjugated.
def vertex (i : R) (x y z w : R × R) :=
  (65536*x.1*y.1*z.1*w.1 +
    1296*(x.1*y.1*(z.2*w.1+z.1*w.2)+(x.2*y.1+x.1*y.2)*z.2*w.2) +
    cross i x y z w + 256*x.2*y.2*z.2*w.2,
   256*x.1*y.1*z.1*w.1 +
    1296*((x.2*y.1+x.1*y.2)*z.1*w.1+x.2*y.2*(z.2*w.1+z.1*w.2)) +
    cross (-i) x y z w + 65536*x.2*y.2*z.2*w.2)

def P (q : R) := 16384+648*q-527*q^2+648*q^3+64*q^4
def Q (q : R) := 64+648*q-527*q^2+648*q^3+16384*q^4
def F (q : R) := 64-15672*q-16847*q^2-15672*q^3+64*q^4

theorem substitute (i q a b d e : R) :
    vertex i (line q a) (line q b) (line q d) (line q e) =
      (4*P q*(a*b*d*e),4*Q q*(a*b*d*e)) := by
  simp only [vertex,cross,line,P,Q,Prod.mk.injEq]
  constructor <;> grind

theorem factor (q : R) : Q q-q*P q = (1-q)*F q := by
  unfold Q P F
  grind

-- z=q+1/q. These implications require no division.
theorem reciprocal (q z : R) (h : q*z=q^2+1) :
    F q = q^2*(64*z^2-15672*z-16975) := by
  unfold F
  have h2 : (q*z)^2 = (q^2+1)^2 := by rw [h]
  grind

theorem discriminant (z : R) :
    (128*z-15672)^2-249957184 = 256*(64*z^2-15672*z-16975) := by grind

theorem fixed (i q a b d e : R) (root : F q = 0) :
    vertex i (line q a) (line q b) (line q d) (line q e) =
      line q (4*P q*(a*b*d*e)) := by
  have h := factor q
  rw [root] at h
  rw [substitute]
  simp only [line,Prod.mk.injEq]
  grind

theorem realLine (c : R → R) (cm : ∀ x y, c (x*y) = c x * c y)
    (q a : R) (real : c q=q) :
    starPair c (line q a) = line q (c a) := by
  simp [starPair,line,cm,real]

-- Gain includes the coefficient normalization and local scalar transport.
-- No division by an incident amplitude occurs.
theorem quartic (i q g a b d e : R) (root : F q = 0)
    (gain : g*(4*P q) = 1) (c : R → R) (cm : ∀ x y, c (x*y) = c x * c y)
    (real : c q=q) :
    scale g (vertex i (line q a) (line q b) (starPair c (line q d))
      (starPair c (line q e))) = line q (a*b*c (d*e)) := by
  rw [realLine c cm q d real, realLine c cm q e real, fixed i q a b _ _ root, cm]
  simp only [line,scale,Prod.mk.injEq]
  constructor <;> grind

theorem path (q b x : R) :
    scale b (line q x) = line q (b*x) := by
  simp only [line,scale,Prod.mk.injEq]
  grind

theorem merge (q x y : R) :
    join (line q x) (line q y) = line q (x+y) := by
  simp only [line,join,Prod.mk.injEq]
  grind

theorem cancel (q x : R) :
    join (line q x) (scale (-1) (line q x)) = (0,0) := by
  simp only [line,join,scale,Prod.mk.injEq]
  grind

theorem mismatch (q x e : R) :
    join (line q x) (scale (-1) (line (q+e) x)) = (0,-e*x) := by
  simp only [line,join,scale,Prod.mk.injEq]
  grind

theorem opposite (i a b d e : R) :
    vertex i (0,a) (0,b) (0,d) (0,e) = line 256 (256*(a*b*d*e)) := by
  simp only [line,vertex,cross,Prod.mk.injEq]
  constructor <;> grind

end

-- Sign and coefficient bounds with integer denominators.
def D : Int := 10^15
def lo : Int := 4065878172545
def hi : Int := lo+1
def poly (k : Int) :=
  64*D^4-15672*k*D^3-16847*k^2*D^2-15672*k^3*D+64*k^4

theorem bracket :
    0 < lo ∧ lo < hi ∧ 200*hi < D ∧ 0 < poly lo ∧ poly hi < 0 := by decide

-- 1024/75 times the polynomial P/16384 has denominator 1200.
def envelope (u v : Int) :=
  16384*D^4+648*u*D^3-527*v^2*D^2+648*u^3*D+64*u^4

theorem coefficient :
    13655521683832*1200*D^4 < 10^12*envelope lo hi ∧
    10^12*envelope hi lo < 13655521683833*1200*D^4 := by decide

#print axioms substitute
#print axioms factor
#print axioms reciprocal
#print axioms discriminant
#print axioms fixed
#print axioms realLine
#print axioms quartic
#print axioms path
#print axioms merge
#print axioms cancel
#print axioms mismatch
#print axioms opposite
#print axioms bracket
#print axioms coefficient
end Helicity
