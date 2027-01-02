import Std

namespace Bright
variable {R : Type} [Lean.Grind.CommRing R]

-- Numerator of the squared momentum difference.
theorem chord (a b c : R) :
    a^2+b^2-2*a*b*c=(a-b)^2+2*a*b*(1-c) := by grind

-- Polar cosines x,y in the azimuthal integral.
theorem azimuth (x y : R) :
    (1-x*y)^2-(1-x^2)*(1-y^2)=(x-y)^2 := by grind

theorem beats (a b c d : R) :
    a*b-c*d=(a-c)*b+c*(b-d) := by grind

theorem commonPhase (a b u v : R) (h : u*v=1) :
    (u*a)*(v*b)=a*b := by
  rw [show (u*a)*(v*b)=(u*v)*(a*b) by grind,h]
  grind

-- A matched reference removes the local motion for each yaw mode.
theorem localRead (c g w p b : R) (hw : w=c+g+p) (hb : b=p) :
    w-b=c+g := by grind

theorem reaction (c g u v : R) :
    (c+g-u)+(-c+u+v)+(-v)=g := by grind

theorem factors (s w : R) :
    (s+w)^2-s^2=2*w*s+w^2 := by grind

-- Interior and boundary springs exert opposite torques.
theorem springs (a b c k : R) :
    k*(a-b)+k*(2*b-a-c)+k*(c-b)=0 := by grind

theorem dither (a b c d e f : R) (h : a*b=c*d) (j : e*b=f*a) :
    (e*b)*b=f*(c*d) := by rw [j, ←h]; grind

theorem speed (x y : Nat) (hx : x ≤ 4300) (hy : y ≤ 30) :
    x+y<5000 := by omega

#print axioms chord
#print axioms azimuth
#print axioms beats
#print axioms commonPhase
#print axioms localRead
#print axioms reaction
#print axioms factors
#print axioms springs
#print axioms dither
#print axioms speed

end Bright
