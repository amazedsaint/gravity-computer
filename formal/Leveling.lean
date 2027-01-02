import Std

namespace Leveling
variable {R : Type} [Lean.Grind.CommRing R]

theorem inertia (m d a : R) :
    (m+d)*a^2 + (m-d)*a^2 = 2*m*a^2 := by grind

theorem weight (m d a g : R) :
    (m+d)*a*g - (m-d)*a*g = 2*d*a*g := by grind

theorem external (c e u : R) :
    -(c+u)+(e+u) = -c+e := by grind

theorem pair (a b c d : R) :
    a*b-c*d=(a-c)*b+c*(b-d) := by grind

-- A unit radial projector maps the radial component to -2 times itself
-- and leaves the transverse plane alone, after removing the inverse cube.
theorem hessian (x y z : R) :
    4*(x^2+y^2+z^2)-((-2*x)^2+y^2+z^2)=3*(y^2+z^2) := by grind

-- In 0.0001 pN m units. The sense budget totals 14.5845 pN m.
theorem reserve (position redistribution tilt motor : Nat)
    (hp : position ≤ 40810) (hm : redistribution ≤ 470)
    (ht : tilt ≤ 58840) (hd : motor ≤ 39725) :
    position + redistribution + tilt + 6000 + motor ≤ 145845 := by omega

theorem productVariation (x y a b : R) :
    x*a-y*b=x*(a-b)+(x-y)*b := by grind

-- Cost of the two off-diagonal blocks by squared Cauchy.
theorem cross (a b c d : R) :
    (a^2+b^2)*(c^2+d^2)-(a*d+b*c)^2=(a*c-b*d)^2 := by grind

-- Chord under inverse stereographic projection (coordinates u,v and x,y).
theorem sphere (u v x y : R) :
    (1+u^2+v^2)*(1+x^2+y^2) -
    (4*u*x+4*v*y+(u^2+v^2-1)*(x^2+y^2-1)) = 2*((u-x)^2+(v-y)^2) := by grind

-- Two equal modes in quadrature, with separate infinitesimal phase rates.
theorem clock (a b : R) :
    (1+b)^2+(1-a)^2-2=2*(b-a)+a^2+b^2 := by grind

#print axioms inertia
#print axioms weight
#print axioms external
#print axioms pair
#print axioms hessian
#print axioms reserve
#print axioms productVariation
#print axioms cross
#print axioms sphere
#print axioms clock

end Leveling
