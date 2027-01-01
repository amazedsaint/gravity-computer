import Std

/- Algebra for docs/NullGeometry.md. The overlaps, symmetry laws and
   continuum estimates are inputs. All scalar order tests are integer
   certificates and apply to rational data after clearing denominators. -/
namespace NullGeometry

section
variable {R : Type} [Lean.Grind.CommRing R]

-- Twice the one-source linear response. q is the zz entry of a
-- trace-free coefficient matrix and h is its signed xy entry.
def linear2 (u v z q h : R) := u*(-q+2*h) + v*(-q-2*h) + 2*z*q

theorem twoPorts (u v z q h : R) (trace : u+v+z=0) :
    linear2 u v z q h = 3*z*q + 2*(u-v)*h := by
  have k := congrArg (fun x => x*q) trace
  unfold linear2
  grind

theorem nullBoth (u v z : R) :
    linear2 u v z 0 0 = 0 := by
  unfold linear2
  grind

-- The same determinant supplies the mixed coefficient after both
-- polarizations rotate. This identity imposes no dynamics.
def det (a b c d : R) := a*d-b*c

theorem reflection (a b c d : R) : det c d a b = -det a b c d := by
  unfold det
  grind

theorem sharpArea (a b c d : R) :
    (det a b c d)^2 + (a*c+b*d)^2 = (a^2+b^2)*(c^2+d^2) := by
  unfold det
  grind

-- L = (c,t), R = q*(-t,c). The scale q may differ from one.
theorem rotatedMix (c t q : R) :
    det c t (-q*t) (q*c) = q*(c^2+t^2) := by
  unfold det
  grind

theorem rotatedMean (c t q s : R) :
    s*(c*t-(-q*t)*(q*c)) = s*(1+q^2)*c*t := by grind

-- Rational direction (c,t) proportional to (1-w²,2w).
theorem unitCircle (w : R) :
    (1-w^2)^2+(2*w)^2 = (1+w^2)^2 := by grind

theorem equalized (a b m : R) :
    -m + (-m)*a + (-m)*b + m*a*b = m*(-1-a-b+a*b) := by grind

end

-- Error guard for a rounded orthogonal pair (c,t),(-t,c) divided
-- by a common denominator. Multiplying the readouts by its square
-- gives mean 2*s*c*t and mixed amplitude m*(c*c+t*t).
-- With common negative detuning -g, the three negative rows are
-- bounded above by -margin and row 11 below by margin, even after
-- arbitrary per-row errors of at most e.
theorem roundedGuard (s c t m g e margin : Int)
    (biasHi : 2*s*c*t + m*(c*c+t*t) ≤ e)
    (biasLo : -e ≤ 2*s*c*t + m*(c*c+t*t))
    (mix : e+e+margin ≤ 2*(m*(c*c+t*t)))
    (drive : e+e+margin ≤ 2*g)
    (d00 d01 d10 d11 : Int) (h00 : d00 ≤ e) (h01 : d01 ≤ e)
    (h10 : d10 ≤ e) (h11 : -e ≤ d11) :
    2*s*c*t - 2*g + m*(c*c+t*t) + d00 ≤ -margin ∧
    2*s*c*t - m*(c*c+t*t) + d01 ≤ -margin ∧
    2*s*c*t - m*(c*c+t*t) + d10 ≤ -margin ∧
    margin ≤ 2*s*c*t + 2*g + m*(c*c+t*t) + d11 := by omega

-- At first contact z = (B*sqrt(2)-A)/D. Given the coefficients
-- computed by null_geometry.py these tests certify -373074 < 10^11 z < -373073.
def A : Nat := 8208206595630580676986800910067709184358400
def B : Nat := 5804078545150526332996811440088906413369295
def D : Nat := 1082193224168957201695112511356928
def L : Nat := 141421356237309504880168872420969807856967187
def S : Nat := 10^44

theorem firstContact :
    L^2 < 2*S^2 ∧ 2*S^2 < (L+1)^2 ∧
    A*S*10^11 < B*L*10^11+373074*D*S ∧
    B*(L+1)*10^11+373073*D*S < A*S*10^11 := by decide +kernel

#print axioms firstContact
#print axioms twoPorts
#print axioms nullBoth
#print axioms reflection
#print axioms sharpArea
#print axioms rotatedMix
#print axioms rotatedMean
#print axioms unitCircle
#print axioms equalized
#print axioms roundedGuard
end NullGeometry
