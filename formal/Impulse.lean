import Std

/- Algebra in the continuous pulse argument. The integral inequalities
   and the link to emission and receiver mechanics remain analytic. -/
namespace Impulse
variable {R : Type} [Lean.Grind.CommRing R]

theorem accounting (a b loss : R) (total : a+b+loss=1) :
    1-(a-b)=loss+2*b ∧ 1+(a-b)=loss+2*a := by grind

theorem critical (d u : R) :
    (d+u) = d*(1+u)+(1-d)*u := by grind

theorem lag (s t : R) :
    2*s*t=s^2+t^2-(s-t)^2 := by grind

theorem passivity (a b s f : R) :
    (2*a-s)^2+(2*b)^2+4*(a*(s-a-f*b)+b*(f*a-b))=s^2 := by grind

theorem port (a b s : R) :
    (2*a-s)^2+(2*b+s)^2-((2*a-s)^2+(2*b-s)^2)=8*b*s := by grind

theorem opposition (u v e : R) :
    (1+e)*u-(1-e)*v=(u-v)+e*(u+v) := by grind

-- Divergence of the singular transverse field d/|d|^2.
theorem trace (x y : R) :
    (x^2+y^2-2*x^2)+(x^2+y^2-2*y^2)=0 := by grind

-- After tracing the free displacements and adding the metric term.
theorem strain (r d u p q : R) (distance : p^2+q^2=d) :
    2*d*(u*r^2-2*r^4)+(p^2+q^2)*(4*r^4-2*d*r^2-3*u*d) =
    d*(2*u*r^2-2*d*r^2-3*u*d) := by
  rw [distance]
  grind

#print axioms accounting
#print axioms critical
#print axioms lag
#print axioms passivity
#print axioms port
#print axioms opposition
#print axioms trace
#print axioms strain
end Impulse
