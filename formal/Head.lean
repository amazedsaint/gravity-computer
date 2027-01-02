import Std
namespace Head
variable {R : Type} [Lean.Grind.CommRing R]

theorem fourfold (x y : R) :
    x+y+(-x)+(-y)=0 ∧ y+(-x)+(-y)+x=0 := by constructor <;> grind

theorem products (x y : R) : x*y+y*(-x)+(-x)*(-y)+(-y)*x=0 := by grind

theorem horizontal (x y : R) : x^2+y^2+(-x)^2+(-y)^2=2*(x^2+y^2) := by grind

theorem lever (x y X Y : R) : y*(X-x)-x*(Y-y)=X*y-Y*x := by grind

theorem mirror (x y X Y : R) : (X*(-y)-(-Y)*x) = -(X*y-Y*x) ∧
    (X-x)^2+(-Y-(-y))^2=(X-x)^2+(Y-y)^2 := by constructor <;> grind

theorem split (m b t : R) : m*(1+b)*t+m*(1-b)*(-t)=2*m*b*t := by grind

theorem shifted (x y z u v : R) : (x-z*u)*y-(y-z*v)*x=z*(v*x-u*y) := by grind

theorem calibration (a b c d p q : R) : d*(a*p+b*q)-b*(c*p+d*q)=(a*d-b*c)*p := by grind

-- The three outer channels split into their sum and a zero-sum pair.
theorem contrast (x y z d h b t : R) :
    (d*x+h*(y+z)+b*t)-(d*y+h*(x+z)+b*t)=(d-h)*(x-y) := by grind

theorem ring (x y z d h b t : R) :
    (d*x+h*(y+z)+b*t)+(d*y+h*(x+z)+b*t)+(d*z+h*(x+y)+b*t)=
    (d+2*h)*(x+y+z)+3*b*t := by grind

theorem roots (d b h t : R) : (d-t)*(d+2*h-t)-3*b^2=(d+h-t)^2-(h^2+3*b^2) := by grind

theorem affineNorm (t x y v : R) (h : y^2+3*x^2=3*v) :
    9*t^2+(t+2*x)^2+(t-x+y)^2+(t-x-y)^2=12*t^2+6*v := by
  have h2 := congrArg (fun u => 2*u) h
  grind

#print axioms fourfold
#print axioms products
#print axioms horizontal
#print axioms lever
#print axioms mirror
#print axioms split
#print axioms shifted
#print axioms calibration
#print axioms contrast
#print axioms ring
#print axioms roots
#print axioms affineNorm
end Head
