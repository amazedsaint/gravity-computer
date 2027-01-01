import Std

/- Cleared polynomial identities for s=x+i y, b=p+i q, with
   (s',b')=(conj(s)*b,-s^2). Primes below mean the displayed directional
   derivatives evaluated on the vector field. The calculus, solution
   existence and physical realization of the interaction are separate. -/
namespace Parametric

def sx (x y p q : Int) := x*p+y*q
def sy (x y p q : Int) := x*q-y*p
def bp (x y : Int) := y^2-x^2
def bq (x y : Int) := -2*x*y

def sq (x y : Int) := x^2+y^2
def E (x y p q : Int) := sq x y + sq p q
def W (x y p q : Int) := 2*sq x y + sq p q
def dot (u v p q : Int) := (u^2-v^2)*p + 2*u*v*q
def flux (u v p q : Int) := 2*u*v*p - (u^2-v^2)*q

theorem signSymmetry (x y p q : Int) :
    sx (-x) (-y) p q = -sx x y p q ∧ sy (-x) (-y) p q = -sy x y p q ∧
    bp (-x) (-y) = bp x y ∧ bq (-x) (-y) = bq x y := by
  unfold sx sy bp bq
  grind

-- Directional derivative of E = |s|^2+|b|^2.
theorem energyDerivative (x y p q : Int) :
    2*x*sx x y p q + 2*y*sy x y p q + 2*p*bp x y + 2*q*bq x y = 0 := by
  unfold sx sy bp bq
  grind

-- flux is Im(s^2 conj b). Plug the vector field into its derivative.
theorem fluxDerivative (x y p q : Int) :
    (2*y*p-2*x*q)*sx x y p q + (2*x*p+2*y*q)*sy x y p q +
    2*x*y*bp x y - (x^2-y^2)*bq x y = 0 := by
  unfold sx sy bp bq
  grind

-- Transfer rate of signal power. Its square is controlled by the invariant.
theorem signalTransfer (x y p q : Int) :
    2*x*sx x y p q + 2*y*sy x y p q = 2*dot x y p q := by
  unfold sx sy dot
  grind

theorem cauchyIdentity (u v p q : Int) :
    (dot u v p q)^2 + (flux u v p q)^2 = (sq u v)^2 * sq p q := by
  unfold dot flux sq
  grind

theorem cauchy (u v p q : Int) :
    (dot u v p q)^2 ≤ (sq u v)^2 * sq p q := by
  rw [← cauchyIdentity]
  have := Int.sq_nonneg (flux u v p q)
  omega

-- W = 2 N^2 is twice the weighted variation norm squared.
-- (u,v,r,t) denotes the variation of (x,y,p,q).
def dW (u v r t du dv dr dt : Int) := 4*(u*du+v*dv) + 2*(r*dr+t*dt)

theorem linearized (x y p q u v r t : Int) :
    dW u v r t (sx u v p q + sx x y r t) (sy u v p q + sy x y r t)
      (2*y*v-2*x*u) (-2*(x*v+y*u)) = 4*dot u v p q := by
  unfold dW sx sy dot
  grind

def differenceRate (x y p q u v r t : Int) :=
  dW u v r t (sx (x+u) (y+v) (p+r) (q+t) - sx x y p q)
    (sy (x+u) (y+v) (p+r) (q+t) - sy x y p q)
    (bp (x+u) (y+v) - bp x y) (bq (x+u) (y+v) - bq x y)

-- For finite differences it is the midpoint pump that enters.
theorem midpointRate (x y p q u v r t : Int) :
    differenceRate x y p q u v r t = 2*dot u v (2*p+r) (2*q+t) := by
  unfold differenceRate dW sx sy bp bq dot
  grind

theorem cubicCorrection (x y p q u v r t : Int) :
    differenceRate x y p q u v r t = 4*dot u v p q + 2*dot u v r t := by
  rw [midpointRate]
  unfold dot
  grind

theorem finiteDifferenceExample :
    differenceRate 0 0 0 0 1 0 1 0 = 2 ∧ 4*dot 1 0 0 0 = 0 := by decide

theorem midpointBound (p q r t B : Int)
    (left : sq p q ≤ B^2) (right : sq (p+r) (q+t) ≤ B^2) :
    sq (2*p+r) (2*q+t) ≤ 4*B^2 := by
  have h : sq (2*p+r) (2*q+t) + sq r t = 2*(sq p q + sq (p+r) (q+t)) := by
    unfold sq
    grind
  have h' : 0 ≤ sq r t := Int.add_nonneg (Int.sq_nonneg r) (Int.sq_nonneg t)
  omega

theorem weightBound (u v r t : Int) : 4*(sq u v)^2 ≤ (W u v r t)^2 := by
  have h : 0 ≤ sq u v := Int.add_nonneg (Int.sq_nonneg u) (Int.sq_nonneg v)
  have k : 0 ≤ sq r t := Int.add_nonneg (Int.sq_nonneg r) (Int.sq_nonneg t)
  have z := Int.mul_nonneg h k
  have w := Int.sq_nonneg (sq r t)
  unfold W
  grind

-- |W'|^2 ≤ 4 B^2 W^2 when the pump amplitudes are bounded by B.
theorem differenceBound (x y p q u v r t B : Int)
    (left : sq p q ≤ B^2) (right : sq (p+r) (q+t) ≤ B^2) :
    (differenceRate x y p q u v r t)^2 ≤ 4*B^2*(W u v r t)^2 := by
  rw [midpointRate]
  have c := cauchy u v (2*p+r) (2*q+t)
  have m := Int.mul_le_mul_of_nonneg_left (midpointBound p q r t B left right)
    (Int.sq_nonneg (sq u v))
  have w := Int.mul_le_mul_of_nonneg_right (weightBound u v r t) (Int.sq_nonneg B)
  grind

-- Exact nonnegative gap in N^4 - N(F)^2, multiplied by four.
theorem quadraticGap (u v r t : Int) :
    (W u v r t)^2 - 2*W (sx u v r t) (sy u v r t) (bp u v) (bq u v) =
    2*(sq u v)^2 + (sq r t)^2 := by
  unfold W sq sx sy bp bq
  grind

theorem quadraticBound (u v r t : Int) :
    2*W (sx u v r t) (sy u v r t) (bp u v) (bq u v) ≤ (W u v r t)^2 := by
  have h := quadraticGap u v r t
  have a := Int.sq_nonneg (sq u v)
  have b := Int.sq_nonneg (sq r t)
  omega

-- Orthogonal real mixers, applied to both quadratures. Denominators cleared.
theorem splitter (a b : Int) : (a+b)^2 + (a-b)^2 = 2*(a^2+b^2) := by
  grind

theorem tritter (a b c : Int) :
    2*(-(a+b+c))^2 + 3*(a-b)^2 + (a+b-2*c)^2 = 6*(a^2+b^2+c^2) := by
  grind

-- With the other input zero, a tap sends 11/50 of the amplitude to
-- the signal and sqrt(2379)/50 to the retained mode. Square and clear.
theorem tapEnergy (a b : Int) :
    sq (11*a) (11*b) + 2379*sq a b = 50^2*sq a b := by
  unfold sq
  grind

-- Input sign +1 encodes bit zero. The inverting sum -(a+b+1) has
-- the required sign on all rows and unit ideal margin or better.
def sign (a : Bool) : Int := if a then -1 else 1

theorem nandSign (a b : Bool) :
    1 ≤ sign (!(a && b)) * (-(sign a + sign b + 1)) := by
  cases a <;> cases b <;> decide

theorem nandMargin (a b : Bool) (x y z d r s : Int)
    (hd : 0 ≤ d)
    (hx : -r ≤ x-sign a*d ∧ x-sign a*d ≤ r)
    (hy : -r ≤ y-sign b*d ∧ y-sign b*d ≤ r)
    (hz : -s ≤ z-d ∧ z-d ≤ s) :
    d-2*r-s ≤ sign (!(a && b)) * (-(x+y+z)) := by
  cases a <;> cases b <;> simp [sign] at * <;> omega

#print axioms signSymmetry
#print axioms energyDerivative
#print axioms fluxDerivative
#print axioms signalTransfer
#print axioms cauchyIdentity
#print axioms cauchy
#print axioms linearized
#print axioms midpointRate
#print axioms cubicCorrection
#print axioms finiteDifferenceExample
#print axioms midpointBound
#print axioms weightBound
#print axioms differenceBound
#print axioms quadraticGap
#print axioms quadraticBound
#print axioms splitter
#print axioms tritter
#print axioms tapEnergy
#print axioms nandSign
#print axioms nandMargin

end Parametric
