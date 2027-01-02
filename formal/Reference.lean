import Std

namespace Reference
variable {R : Type} [Lean.Grind.CommRing R]

-- Equal normalized suspensions remove the common base acceleration.
theorem subtraction (D x r u a : R) (h : D*x=u-a) (k : D*r= -a) :
    D*(x-r)=u := by grind

-- D times the base balance in transform variables.
theorem reaction (D E b s f m n : R)
    (h : D*E*b = -s^2*(m*f+n*(D-s^2)*b)) :
    (D*E+n*s^2*(D-s^2))*b = -m*s^2*f := by grind

theorem residual (D P r b s f m : R)
    (h : P*b = -m*s^2*f) (hr : D*r= -s^2*b) :
    D*P*r=m*s^4*f := by grind

-- Shared pump closure, valid component by component and for helicity signs.
theorem exchange (s d h k a b : R) (u : s+h=d+a) (v : s+k=d+b) :
    h+b=k+a := by grind

-- If the magnitudes of the four pump products are x,y,u,v,
-- the products along the two diagonals coincide.
theorem products (a b c d : R) : (a*c)*(b*d)=(a*d)*(b*c) := by grind

-- Recover the three action invariants from real quartet currents.
theorem balances (x y z : R) :
    (-x-y)+(x+y)=0 ∧ (-x-z)+(x+z)=0 ∧ (-y+z)+(y-z)=0 ∧
    (x+y)-(x+z)-(y-z)=0 := by grind

-- Uppercase variables represent conjugates in the characteristic determinant.
theorem characteristic (t a b c A B C : R) :
    t*(t*t-c*C)-A*(-a*t-c*b)+B*(a*C+t*b) =
    t^3+(a*A+b*B-c*C)*t+A*c*b+B*C*a := by grind

#print axioms subtraction
#print axioms reaction
#print axioms residual
#print axioms exchange
#print axioms products
#print axioms balances
#print axioms characteristic
end Reference
