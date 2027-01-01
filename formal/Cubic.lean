import Std

/- Exact finite algebra used in the cubic routing estimates. -/
namespace Cubic

variable {R : Type} [Lean.Grind.CommRing R]

theorem com (x : R) : (2*x)^2 + (1-x^2)^2 = (1+x^2)^2 := by grind

theorem spin (a b c d : R) :
    (-b)*(-d)-a*c = -(a*c-b*d) ∧ (-b)*c+a*(-d) = -(a*d+b*c) := by grind

theorem conjugatePair (a b x y : R) :
    a*(a*x+b*y)-b*(a*y-b*x) = (a^2+b^2)*x ∧
    b*(a*x+b*y)+a*(a*y-b*x) = (a^2+b^2)*y := by grind

theorem dominant (t u : R) :
    (t+u)^4-t^4-u^4 = 2*t*u*(2*t^2+3*t*u+2*u^2) := by grind

-- Delta energies in the four isolated ports. Momentum components
-- scaled by 1/a and 1/b in the appropriate screen.
theorem exchange (s h d r : R)
    (energy : s+h+d+r=0) (y : s+r=0) (x : s-h+d-r=0)
    (cancel : ∀ v : R, 2*v=0 → v=0) :
    h=s ∧ d=r ∧ s = -r := by
  have eq : 2*(s-h)=0 := by grind
  have := cancel (s-h) eq
  grind

theorem pumpCost (s h : R) : (s+h)^2-4*s*h=(s-h)^2 := by grind

theorem counts : 18-9-4-1 = 4 ∧ 9+3-8 = 4 ∧
    2^5-2-5-1 = 24 ∧ 21 > 20 := by decide

#print axioms com
#print axioms spin
#print axioms conjugatePair
#print axioms dominant
#print axioms exchange
#print axioms pumpCost
#print axioms counts

end Cubic
