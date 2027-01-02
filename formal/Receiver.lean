import Std

namespace Receiver
variable {R : Type} [Lean.Grind.CommRing R]

-- Reflection about a unit normal and the moving plane intersection.
theorem specular (x y z u v w : R) (h : u^2+v^2+w^2=1) :
    let d := x*u+y*v+z*w
    (x-2*d*u)^2+(y-2*d*v)^2+(z-2*d*w)^2=x^2+y^2+z^2 := by
  dsimp
  have aux := congrArg (fun t => 4*(x*u+y*v+z*w)^2*t) h
  grind

theorem intersection (a b x y u v t : R) (h : t*(a*u+b*v)=x*u+y*v) :
    (t*a-x)*u+(t*b-y)*v=0 := by grind

theorem screen (x y a b L t : R) (h : x+t*a=L) :
    a*(y+t*b)=a*y+(L-x)*b := by grind

-- sin(2i)cos(2w) - cos(2i)sin(2w), for c,s and u,v the two cosine/sine pairs.
theorem oblique (c s u v : R) :
    2*s*c*(u^2-v^2)-(c^2-s^2)*2*u*v=2*(s*u-c*v)*(c*u+s*v) := by grind

theorem normal (x y c s : R) :
    -2*s*(c*x-s*y)=(-2*s*c)*x+2*s^2*y := by grind

-- Horizontal projection of the rotated unit normal.
theorem projected (a b u v d : R) :
    (a-u*d)^2+(b-v*d)^2=a^2+b^2-2*d*(a*u+b*v)+d^2*(u^2+v^2) := by grind

-- Power of the base, relative drag and rotor.
theorem work (v base spring drag : R) :
    let f := -spring-drag*(v-base)
    v*f+spring*(v-base)+drag*(v-base)^2=f*base := by dsimp; grind

-- Weighted square identity used in a symmetric kernel norm estimate.
theorem weighted (x y a b : R) :
    (b*x)^2+(a*y)^2-2*a*b*x*y=(b*x-a*y)^2 := by grind

theorem residual (y r d v : R) :
    (y-r*v)^2-d^2*v^2=(y-(r+d)*v)*(y-(r-d)*v) := by grind

theorem angular (u v x y : R) :
    (u*x+v*y)^2+(v*x-u*y)^2=(u^2+v^2)*(x^2+y^2) := by grind

#print axioms specular
#print axioms intersection
#print axioms screen
#print axioms oblique
#print axioms normal
#print axioms projected
#print axioms work
#print axioms weighted
#print axioms residual
#print axioms angular
end Receiver
