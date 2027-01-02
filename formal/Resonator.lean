import Std

namespace Resonator
variable {R : Type} [Lean.Grind.CommRing R]

-- One-sided cavity reflection, quadrature and reciprocal inputs.
theorem circle (f : R) :
    (1-f^2)^2+(2*f)^2=(1+f^2)^2 := by grind

theorem hybrid (x y : R) :
    (x^2+(y+1)^2)-(x^2+(y-1)^2)=4*y := by grind

theorem reciprocal (x y : R) (eq : x*y=1) :
    2*x*(1+y^2)=2*y*(1+x^2) := by
  have := congrArg (fun z => (2*y-2*x)*z) eq
  grind

theorem stationary (x : R) :
    1+x^2-2*x=(x-1)^2 := by grind

#print axioms circle
#print axioms hybrid
#print axioms reciprocal
#print axioms stationary
-- Schwarzschild potentials after clearing 3 times the square of
-- d = r^2 (n r + 3), with p = n(n+1)/3 in geometric units.
theorem odd (r n : R) :
    2*n*(n+1)*3*(r-2)*(r^2*(n*r+3))+27*(r-2)^2
    -9*(r-2)*(r*(n*r+3)-(r-2)*(3*n*r+6))
    = 3*(r-2)*((2*n+2)*r-6)*(n*r+3)^2 := by grind

theorem even (r n : R) :
    2*n*(n+1)*3*(r-2)*(r^2*(n*r+3))+27*(r-2)^2
    +9*(r-2)*(r*(n*r+3)-(r-2)*(3*n*r+6))
    = 6*(r-2)*(n^2*(n+1)*r^3+3*n^2*r^2+9*n*r+9) := by grind

theorem peak (r : R) :
    (2*r-3)*r - 4*(r-1)*(r-2) = -(2*r^2-9*r+8) := by grind

#print axioms odd
#print axioms even
#print axioms peak
end Resonator
