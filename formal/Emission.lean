import Std

/- Algebra of the free endpoint correction, fold and passive merger.
   Metric integration, angular averaging and energy inequalities are analytic. -/
namespace Emission

variable {R : Type} [Lean.Grind.CommRing R]

theorem balance (e m : R) :
    (m+e)^2-e^2=m^2+2*m*e ∧ e + (-e) = 0 := by grind

-- The delay, lapse and mirror displacement are scaled by 4 R^3.
theorem clock (r w a lm lp : R) :
    4*r^3*lm - (2*r^3*(lm+lp)-2*r^2*(w-r))
      + (2*r^3*(lp-lm)-a*(w^2-r^2)) =
    (w-r)*(2*r^2-a*(w+r)) := by grind

-- Sum of the incoming delay, longitudinal displacement and transverse ray delay.
theorem fold (lm lp common arc zterm : R) :
    2*lm + (lp-lm-zterm) + (common-lm-lp-2*arc) =
    common-zterm-2*arc := by grind

theorem radial (r a d p w : R) (radius : r^2=a^2+d^2) :
    -p*(w-r)*(r+a) = -p*(w-a)*(r+a)+p*d^2 := by
  have := congrArg (fun x => p*x) radius
  grind

-- For a gauge boundary term at the mirror, the two ray integrals change
-- by opposite endpoint values, compensated by the mirror displacement.
theorem gauge (t z x : R) :
    (t-z) - (t+x) + (z+x) = 0 := by grind

theorem merger (u v : R) :
    (u+v)^2+(u-v)^2 = 2*(u^2+v^2) := by grind

theorem load (x y budget : R) (cost : x+y=budget) :
    (2*x-budget)+(2*y-budget) = 0 := by grind

-- Arms after a quarter turn, with a common unit phasor (c,s).
theorem fork (u v c s : R) (unit : c^2+s^2=1) :
    (c*u-s*v)^2+(s*u+c*v)^2=u^2+v^2 ∧
    (c*u+s*v)^2+(s*u-c*v)^2=u^2+v^2 := by
  have := congrArg (fun x => x*(u^2+v^2)) unit
  grind

#print axioms fork
#print axioms balance
#print axioms clock
#print axioms fold
#print axioms radial
#print axioms gauge
#print axioms merger
#print axioms load
end Emission
