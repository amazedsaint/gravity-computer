import Std

/- Finite identities for a held drive and one delayed return.
   The positivity and delay estimates are analytic. -/
namespace Settling

variable {R : Type} [Lean.Grind.CommRing R]

theorem rail (s f y : R) (bit : s^2=1) (law : (1+f^2)*y=2*f) :
    (1+f^2)*(1-s*y)=(f-s)^2 := by
  have := congrArg (fun z => s*z) law
  grind

theorem eliminate (f c y ret dc dy ddy d : R) (first : d*dc=2-c-f*ret)
    (second : dy=f*c-y) (held : ddy=f*dc-dy) :
    d*ddy+(1+d)*dy+y+f^2*ret=2*f := by
  have := congrArg (fun z => f*z) first
  have := congrArg (fun z => d*z) held
  grind

theorem dissipation (u v w f : R) :
    u*(-u-f*w)+v*(f*u-v) = -(u^2+v^2)+f*u*(v-w) := by grind

theorem shift (h dh ddh a d : R) :
    d*(ddh-2*a*dh+a^2*h)+(1+d)*(dh-a*h)+h =
    d*ddh+(1+d-2*a*d)*dh+(1-a)*(1-d*a)*h := by grind

-- exp(x) ≤ 1/(1-x) for 0 ≤ x < 1. At x=1/5 use 5/4,
-- at x=3/200 use 200/197. Compare squared contraction constants.
theorem margins :
    121*5 < 18*40 ∧ 121*131*200^2*100 < 49*100*400*197^2 := by decide

#print axioms rail
#print axioms eliminate
#print axioms dissipation
#print axioms shift
#print axioms margins

end Settling
