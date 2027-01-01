import Std

/- Polynomial and integer checks for the proposed mode experiments.
   Geometric dynamics and analytic estimates are outside these statements. -/
namespace Coherence

def sign (negative : Bool) : Int := if negative then -1 else 1

-- At z = (x + i y)/d the following are the numerators of 2 d^3 S(z).
-- S(z) = z + conj(z)/2 - z |z|^2/2.
def real2 (x y d : Int) : Int := 3*x*d^2 - x*(x^2+y^2)
def imag2 (x y d : Int) : Int := y*d^2 - y*(x^2+y^2)

theorem cubicReal (negative : Bool) (x y d : Int) :
    real2 (sign negative*d+x) y d - 2*sign negative*d^3 =
    -sign negative*d*(3*x^2+y^2) - x*(x^2+y^2) := by
  cases negative <;> simp [sign, real2] <;> grind

theorem cubicImag (negative : Bool) (x y d : Int) :
    imag2 (sign negative*d+x) y d =
    -2*sign negative*d*x*y - y*(x^2+y^2) := by
  cases negative <;> simp [sign, imag2] <;> grind

-- The leading vector has norm at most 3 |u|^2. The cubic norm is |u|^3.
-- Both are still in the doubled coordinates.
theorem quadraticNorm (x y : Int) :
    (3*x^2+y^2)^2 + (2*x*y)^2 + 8*y^2*(x^2+y^2) = 9*(x^2+y^2)^2 := by
  grind

theorem cubicNorm (x y : Int) :
    (x*(x^2+y^2))^2 + (y*(x^2+y^2))^2 = (x^2+y^2)^3 := by
  grind

-- eta = n/m. The radius d is radiusNum / radiusDen.
-- E = ((3+d)d^2 + eta (3(1+d) + (1+d)^3))/2.
def radiusNum (n m : Nat) := 205*m + 2205*n
def radiusDen (m : Nat) := 1000*m

def errorNum (n m : Nat) :=
  let u := radiusNum n m
  let v := radiusDen m
  m*(3*v+u)*u^2 + n*(3*(v+u)*v^2 + (v+u)^3)

def errorDen (m : Nat) := 2*m*(radiusDen m)^3

theorem insideBox : 10 * errorNum 75 10000 < errorDen 10000 := by decide
theorem outsideEstimate : errorDen 10000 < 10 * errorNum 76 10000 := by decide

-- A single scalar with symmetric additive uncertainty up to |k|
-- can equalize rows 01 and 11 even before a nonlinear readout.
def scalar (p k noise a b : Int) := p + noise - k*(a+b)

theorem collision (p k : Int) :
    scalar p k k 1 (-1) = scalar p k (-k) (-1) (-1) := by
  unfold scalar
  grind

theorem ambiguous (p k amplitude err : Int) (read : Int → Int)
    (negative : read (scalar p k k 1 (-1)) ≤ -amplitude + err)
    (positive : amplitude - err ≤ read (scalar p k (-k) (-1) (-1))) :
    amplitude ≤ err := by
  rw [collision] at negative
  omega

-- For the separate real rotation let t/d be the sign-corrected drive.
-- R(t/d) - R(l/k), after clearing denominators.
theorem cayleyDifference (t d l k : Int) :
    (2*t*d)*(k^2+l^2) - (2*l*k)*(d^2+t^2) = 2*(t*k-l*d)*(d*k-t*l) := by
  grind

theorem realEndpoints :
    1891^2 - 2000000 = 1575881 ∧
    2111^2 - 2000000 = 2456321 ∧
    1575881 ≤ 2000000 - 111*2111 ∧
    2000000 + 111*2111 ≤ 2456321 ∧
    1575881 * 2456321 < 2000000^2 ∧
    100*(2000000^2 + 1575881^2) - 99*(2*1575881*2000000) =
      100*242912166161 := by decide

-- Here x/d denotes a positive input magnitude and g/k the reference.
theorem controlRange (x d g k : Int) (hd : 0 ≤ d) (hk : 0 ≤ k)
    (hx : 9*d ≤ 10*x) (hx' : 10*x ≤ 11*d)
    (hg : 99*k ≤ 100*g) (hg' : 100*g ≤ 101*k) :
    891*(d*k) ≤ 1000*(x*g) ∧ 1000*(x*g) ≤ 1111*(d*k) := by
  have lo := Int.mul_le_mul hx hg (by omega) (by omega)
  have hi := Int.mul_le_mul hx' hg' (by omega) (by omega)
  constructor <;> grind

-- u/d is a positive control, v/d may have either sign.
theorem onePositive (u v d : Int)
    (hu : 891*d ≤ 1000*u) (hu' : 1000*u ≤ 1111*d)
    (hv : -1111*d ≤ 1000*v) (hv' : 1000*v ≤ 1111*d) :
    1575881*d^2 ≤ 1000000*(2*d^2-(u-d)*(v-d)) ∧
    1000000*(2*d^2-(u-d)*(v-d)) ≤ 2456321*d^2 := by
  have h1 : 0 ≤ 111*d + 1000*(u-d) := by omega
  have h2 : 0 ≤ 111*d - 1000*(u-d) := by omega
  have h3 : 0 ≤ 2111*d + 1000*(v-d) := by omega
  have h4 : 0 ≤ 2111*d - 1000*(v-d) := by omega
  have a := Int.mul_nonneg h1 h3
  have b := Int.mul_nonneg h2 h4
  have c := Int.mul_nonneg h1 h4
  have e := Int.mul_nonneg h2 h3
  have z := Int.sq_nonneg d
  constructor <;> grind

-- The signed controls are -u/d and -v/d.
theorem bothNegative (u v d : Int) (hd : 0 ≤ d)
    (hu : 891*d ≤ 1000*u) (hu' : 1000*u ≤ 1111*d)
    (hv : 891*d ≤ 1000*v) (hv' : 1000*v ≤ 1111*d) :
    1575881*d^2 ≤ 1000000*((u+d)*(v+d)-2*d^2) ∧
    1000000*((u+d)*(v+d)-2*d^2) ≤ 2456321*d^2 := by
  have lo := Int.mul_le_mul (show 1891*d ≤ 1000*(u+d) by omega)
    (show 1891*d ≤ 1000*(v+d) by omega) (by omega) (by omega)
  have hi := Int.mul_le_mul (show 1000*(u+d) ≤ 2111*d by omega)
    (show 1000*(v+d) ≤ 2111*d by omega) (by omega) (by omega)
  constructor <;> grind

-- The desired sign times f, with denominator 2*d^2.
def corrected (a b : Bool) (u v d : Int) : Int :=
  sign (!(a && b)) * ((sign a*u-d)*(sign b*v-d)-2*d^2)

theorem driveInterval (a b : Bool) (u v d : Int) (hd : 0 ≤ d)
    (hu : 891*d ≤ 1000*u) (hu' : 1000*u ≤ 1111*d)
    (hv : 891*d ≤ 1000*v) (hv' : 1000*v ≤ 1111*d) :
    1575881*(2*d^2) ≤ 2000000*corrected a b u v d ∧
    2000000*corrected a b u v d ≤ 2456321*(2*d^2) := by
  cases a <;> cases b <;> simp [corrected, sign]
  · have h := onePositive u v d hu hu' (by omega) hv'
    grind
  · have h := onePositive u (-v) d hu hu' (by omega) (by omega)
    grind
  · have h := onePositive v (-u) d hv hv' (by omega) (by omega)
    grind
  · have h := bothNegative u v d hd hu hu' hv hv'
    grind

-- The lower output is exactly 1 - 242912166161/6483400926161.
-- The upper output is at most 1.01.
theorem sharpReal (t d g k : Int) (hd : 0 ≤ d) (hk : 0 ≤ k)
    (lo : 1575881*d ≤ 2000000*t) (hi : 2000000*t ≤ 2456321*d)
    (hg : 99*k ≤ 100*g) (hg' : 100*g ≤ 101*k) :
    6240488760000*(k*(d^2+t^2)) ≤ 6483400926161*(g*(2*t*d)) ∧
    100*(g*(2*t*d)) ≤ 101*(k*(d^2+t^2)) := by
  have c := Int.mul_nonneg (show 0 ≤ t*2000000 - 1575881*d by omega)
    (show 0 ≤ d*2000000 - t*1575881 by omega)
  have low : 6303524000000*(d^2+t^2) ≤ 6483400926161*(2*t*d) := by grind
  have high : 2*t*d ≤ d^2+t^2 := by
    have h := Int.sq_nonneg (d-t)
    grind
  have nn := Int.add_nonneg (Int.sq_nonneg d) (Int.sq_nonneg t)
  have n := Int.mul_nonneg (show 0 ≤ 2*t by omega) hd
  constructor
  · have h := Int.mul_le_mul hg low (by omega) (by omega)
    grind
  · have h := Int.mul_le_mul hg' high n (by omega)
    grind

-- Full cleared rational input box. The error numerator is sign-adjusted.
theorem sharpBox (a b : Bool) (x y d g k : Int) (hd : 0 < d) (hk : 0 < k)
    (hx : 9*d ≤ 10*x) (hx' : 10*x ≤ 11*d)
    (hy : 9*d ≤ 10*y) (hy' : 10*y ≤ 11*d)
    (hg : 99*k ≤ 100*g) (hg' : 100*g ≤ 101*k) :
    let t := corrected a b (x*g) (y*g) (d*k)
    let v := 2*(d*k)^2
    let den := k*(v^2+t^2)
    let err := den - g*(2*t*v)
    (-242912166161)*den ≤ 6483400926161*err ∧
    6483400926161*err ≤ 242912166161*den := by
  have nd := Int.le_of_lt hd
  have nk := Int.le_of_lt hk
  have hu := controlRange x d g k nd nk hx hx' hg hg'
  have hv := controlRange y d g k nd nk hy hy' hg hg'
  have interval := driveInterval a b (x*g) (y*g) (d*k) (Int.mul_nonneg nd nk)
    hu.1 hu.2 hv.1 hv.2
  intro t v den err
  have nv : 0 ≤ v := Int.mul_nonneg (by decide) (Int.sq_nonneg _)
  have bound := sharpReal t v g k nv nk interval.1 interval.2 hg hg'
  have nonneg : 0 ≤ den := Int.mul_nonneg nk (Int.add_nonneg (Int.sq_nonneg v)
    (Int.sq_nonneg t))
  constructor <;> omega

-- At x=y=-9/10 and g=99/100, u and v have magnitude 891/1000.
theorem attained :
    let t := corrected true true 891 891 1000
    let d : Int := 2 * 1000^2
    6240488760000 * (100*(d^2+t^2)) = 6483400926161 * (99*(2*t*d)) := by
  decide

#print axioms sharpBox
#print axioms driveInterval
#print axioms sharpReal
#print axioms attained
#print axioms controlRange
#print axioms onePositive
#print axioms bothNegative
#print axioms cubicReal
#print axioms cubicImag
#print axioms quadraticNorm
#print axioms cubicNorm
#print axioms insideBox
#print axioms outsideEstimate
#print axioms collision
#print axioms ambiguous
#print axioms cayleyDifference
#print axioms realEndpoints
end Coherence
