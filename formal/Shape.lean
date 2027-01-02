import Std

namespace Shape
variable {R : Type} [Lean.Grind.CommRing R]

-- The cross terms from moving both centers add to twice the dot product.
theorem translate (x a b t : R) :
    (x+a*t)^2+(x+b*t)^2+2*a*b*t^2=x^2+(x+(a+b)*t)^2 := by grind

theorem completeSquare (d q b t : R) :
    d*(q+2*b*t+d*t^2)=(d*q-b^2)+(b+d*t)^2 := by grind

theorem fixedAxis (l r d : R) (h : l*r=l*d) : l*(r-d)=0 := by grind

theorem threeMoves (x y z : R) :
    x^2+(x+y)^2+(x+y)^2+(x+y+z)^2+(x+y+z)^2 =
    x^2+2*(x+y)^2+2*(x+y+z)^2 := by grind

theorem narrow (n : Nat) : (1+2*n)+2=1+2*(n+1) := by omega

theorem currents (r l s t : R) :
    (r-l)*(s+t)-(r+l)*(s-t)=2*(r*t-l*s) := by grind

theorem commonPower (r l s t a b : R) :
    (a*r)*(b*t)-(a*l)*(b*s)=a*b*(r*t-l*s) := by grind

theorem halfDrift (x y e : R) :
    (1-e)^2*x-(1+e)^2*y=(1+e^2)*(x-y)-2*e*(x+y) := by grind

#print axioms translate
#print axioms completeSquare
#print axioms fixedAxis
#print axioms threeMoves
#print axioms narrow
#print axioms currents
#print axioms commonPower
#print axioms halfDrift
end Shape
