import Std

/- Algebra behind the forward kernel and three-path measurement.
   The Hilbert-space estimates and Einstein expansions are separate. -/
namespace Forward

variable {R : Type} [Lean.Grind.CommRing R]

-- Stereographic chord identity after clearing denominators.
theorem chord (a b c d : R) :
    (1+a^2+b^2)*(1+c^2+d^2) -
      (4*a*c+4*b*d+(1-a^2-b^2)*(1-c^2-d^2)) =
    2*((a-c)^2+(b-d)^2) := by grind

theorem shell (s d h r : R) (energy : s+h=d+r) (axis : s-h=d-r) :
    2*s = 2*d ∧ 2*h = 2*r := by grind

-- Two repeated phase steps. Nonmatching Fourier projections vanish.
theorem root (z : R) (hz : 1+z+z^2=0) :
    z^3 = 1 ∧ 1+z^2+z^4 = 0 := by
  have := congrArg (fun x => x*(z-1)) hz
  have := congrArg (fun x => x*(z^2-z+1)) hz
  grind

-- The power in the port with angular mismatch theta, times nine.
theorem fringe (x y : R) (circle : x^2+y^2=1) :
    (1+x+x^2-y^2)^2+(y+2*x*y)^2=(1+2*x)^2 := by
  have := congrArg (fun z => z*(x^2+y^2+2*x-1)) circle
  grind

theorem power (x y a : R) (circle : x^2+y^2=1) (angle : a^2=3) :
    (1+2*x)^2+(1-x+a*y)^2+(1-x-a*y)^2=9 := by
  have := congrArg (fun z => z*y^2) angle
  grind

-- Nonnegative on the centered arc with cos theta >= -1/2.
theorem moment (x : R) :
    (1-x)*(2*x+1)=x-(2*x^2-1) := by grind

theorem leakage (f e : R) :
    1-(f-e)^2 = (1-f^2)+2*f*e-e^2 := by grind

#print axioms chord
#print axioms shell
#print axioms root
#print axioms fringe
#print axioms power
#print axioms moment
#print axioms leakage

end Forward
