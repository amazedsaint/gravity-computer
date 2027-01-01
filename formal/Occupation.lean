import Std

/- The scalar spectral rule on occupation bits. The coordinates u,v,r
   entering H are the fourth powers of complex field magnitudes.
   Multiplying the restorer by three keeps the polynomial integral. -/
namespace Occupation

section
variable {R : Type} [Lean.Grind.CommRing R]

def H (u v r : R) := r^4-u*v*r^2
def restore3 (p : R) := 4*p-p^4  -- p = H^4
def bit (x : Bool) : R := if x then 1 else 0
def word (a b ref : Bool) := ref && !(a && b)

theorem factor (u v r : R) : H u v r = r^2*(r^2-u*v) := by
  unfold H
  grind

theorem absentReference (u v : R) : restore3 ((H u v 0)^4) = 0 := by
  unfold restore3 H
  grind

-- q = |z|^4 is common to the data and the reference.
theorem commonInner (q : R) (a b ref : Bool) :
    H (bit a*q) (bit b*q) (bit ref*q) = bit (word a b ref)*q^4 := by
  cases a <;> cases b <;> cases ref <;> simp [H,bit,word] <;> grind

theorem commonProfile (q : R) (a b ref : Bool) :
    restore3 ((H (bit a*q) (bit b*q) (bit ref*q))^4) =
      bit (word a b ref)*restore3 ((q^4)^4) := by
  rw [commonInner]
  cases word a b ref <;> simp [restore3,bit] <;> grind

theorem nominal (a b ref : Bool) :
    restore3 ((H (bit a : R) (bit b) (bit ref))^4) =
      3*(bit (word a b ref) : R) := by
  have h := commonProfile (1 : R) a b ref
  unfold restore3 at *
  grind

theorem stationaryOne (p : R) :
    3-restore3 p = (p-1)^2*(p^2+2*p+3) := by
  unfold restore3
  grind

-- The zero-word error has a fourth-power factor in the inner reading.
theorem stationaryZero (z : R) :
    restore3 (z^4) = z^4 * (4 - z^12) := by
  unfold restore3
  grind

theorem dividedDifference (a b : R) :
    restore3 b - restore3 a = (b-a)*(4-(b^3+b^2*a+b*a^2+a^3)) := by
  unfold restore3
  grind

theorem innerDifference (s t p : R) :
    t*(t-p)-s*(s-p) = (t-s)*(t+s-p) := by
  grind
end

theorem forks (a b c d : Bool) :
    (word (word a b true) c true, word (word a b true) d true) =
    (!(!(a && b) && c), !(!(a && b) && d)) := by
  simp [word]

-- With N=1000 the denominator of S and P is N^8, and the denominator
-- of H is N^16. If |H| = m / N^16, then phi(H) = num m / den.
def base : Int := 1000^16
def num (m : Int) := 4*m^4*base^12 - m^16
def den : Int := 3*base^16
def sLo : Int := 999^8
def sHi : Int := 1001^8
def activeLo : Int := sLo*(sLo-40^4*1040^4)
def activeHi : Int := sHi^2
def emptyNeg : Int := sLo*(1040^8-sLo)
def emptyPos : Int := sHi*(sHi-960^8)

-- Monotonicity condition throughout the allowed range of data
-- and reference radii, including the larger falsification test.
theorem monotoneDomain : (1050:Int)^8 < 2*998^8 := by decide

theorem occupiedCorners :
    0 < activeLo ∧ activeLo ≤ base ∧ base ≤ activeHi ∧
    num activeHi ≤ num activeLo ∧
    100000*(den-num activeHi) < 912*den := by decide

theorem emptyCorners :
    0 < emptyPos ∧ emptyPos ≤ emptyNeg ∧ emptyNeg < base ∧
    1000*num emptyNeg < 26*den := by decide

theorem largerFailure :
    64*den < 1000*num (1000^8*(1050^8-1000^8)) := by decide

#print axioms factor
#print axioms absentReference
#print axioms commonInner
#print axioms commonProfile
#print axioms nominal
#print axioms stationaryOne
#print axioms stationaryZero
#print axioms dividedDifference
#print axioms innerDifference
#print axioms forks
#print axioms monotoneDomain
#print axioms occupiedCorners
#print axioms emptyCorners
#print axioms largerFailure
end Occupation
