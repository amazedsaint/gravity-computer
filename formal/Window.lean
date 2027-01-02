import Std

namespace Window
variable {R : Type} [Lean.Grind.CommRing R]

theorem pair (a b c d : R) : (a-d)+(b-c)=(a-c)+(b-d) := by grind

theorem drift (a b : R) : a-(a+b)-(a+2*b)+(a+3*b)=0 := by grind

theorem swapped (x y a b : R) :
    (a*x-b*y)+(b*x-a*y)=(a+b)*(x-y) := by grind

theorem beam (x y a b u v : R) :
    (a*(u*x)-b*(v*y))+(b*(u*x)-a*(v*y))=(a+b)*(u*x-v*y) := by grind

theorem axial (a v q : R) (h : a^2+q^2=v^2) : (v-a)*(v+a)=q^2 := by grind

theorem spin (u : R) : (1+u)^2-(1-u)^2=4*u := by grind

theorem deficit (u v : R) : 2*u*(u-v)=(u-v)^2+u^2-v^2 := by grind

theorem window (u v m : R) :
    u*v-m*u*v=(1-m)*u^2+(1-m)*u*(v-u) := by grind

#print axioms pair
#print axioms drift
#print axioms swapped
#print axioms beam
#print axioms axial
#print axioms spin
#print axioms deficit
#print axioms window
end Window
