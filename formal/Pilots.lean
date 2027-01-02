import Std

namespace Pilots
variable {R : Type} [Lean.Grind.CommRing R]

-- The three ring weights times three are t+2x, t-x+y and t-x-y.
-- Here x=v cos(phi), y=sqrt(3) v sin(phi).
theorem constant (t x y : R) :
    3*(1-t)+(t+2*x)+(t-x+y)+(t-x-y)=3 := by grind

theorem axial (t x y c : R) :
    3*(1-t)+((t+2*x)+(t-x+y)+(t-x-y))*c=3*(1-t*(1-c)) := by grind

theorem transverse (t x y : R) :
    2*(t+2*x)-(t-x+y)-(t-x-y)=6*x ∧
    (t-x+y)-(t-x-y)=2*y := by constructor <;> grind

theorem weightSquares (t x y v : R) (h : 3*v^2=3*x^2+y^2) :
    (t+2*x)^2+(t-x+y)^2+(t-x-y)^2=3*t^2+6*v^2 := by
  rw [show (6:R)*v^2=2*(3*v^2) by grind,h]
  grind

theorem trigger (slope shift : R) :
    -(slope*shift)+slope*shift=0 := by grind

theorem clock (left right delay predicted : R) :
    delay*(left-right)+predicted*(right-left)=(predicted-delay)*(right-left) := by grind

theorem allocation (u v x y : R) :
    (u^2+v^2)*(x^2+y^2)-(u*x+v*y)^2=(u*y-v*x)^2 := by grind

-- Translation and tilt blocks of the suspended rotor.
theorem mass (m b h j : R) :
    (m+b)*(j+b*h^2)-(b*h)^2=(m+b)*j+m*b*h^2 := by grind

theorem stiffness (k c h : R) :
    k*(h+k*c^2)-(-k*c)^2=k*h := by grind

theorem equilibrium (k c h t : R) :
    k*(c*t)-k*c*t=0 ∧ (-k*c)*(c*t)+(h+k*c^2)*t=h*t := by
  constructor <;> grind

theorem aligned (x y g : R) : (g*x)*y-(g*y)*x=0 := by grind

theorem modes (a b d m p j s : R) :
    (a+s*m)*(d+s*j)-(b+s*p)^2 =
    (a*d-b^2)+s*(a*j+d*m-2*b*p)+s^2*(m*j-p^2) := by grind

#print axioms constant
#print axioms axial
#print axioms transverse
#print axioms weightSquares
#print axioms trigger
#print axioms clock
#print axioms allocation
#print axioms mass
#print axioms stiffness
#print axioms equilibrium
#print axioms aligned
#print axioms modes
end Pilots
