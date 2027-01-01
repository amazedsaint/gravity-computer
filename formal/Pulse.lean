import Std

/- Finite identities for plane-wave pulse transport. The ODE, interval
   bounds, integration and fixed point argument are in docs/TransportProof.md. -/
namespace Pulse

section
variable {R : Type} [Lean.Grind.CommRing R]

-- From q_out = 0 and p_out = s, infer the launch data in one axis.
theorem launch (a b c d q p s : R) (det : a*d-b*c = 1)
    (hit : a*q+b*p = 0) (slope : c*q+d*p = s) :
    q = -b*s ∧ p = a*s := by
  have h : (a*d-b*c)*q = d*(a*q+b*p)-b*(c*q+d*p) := by grind
  have k : (a*d-b*c)*p = a*(c*q+d*p)-c*(a*q+b*p) := by grind
  rw [det, hit, slope] at h k
  grind

-- The transfer determinant is conserved under each drift and pulse.
theorem compose (a b c d e f g h : R) :
    (a*e+b*g)*(c*f+d*h) - (a*f+b*h)*(c*e+d*g) =
      (a*d-b*c)*(e*h-f*g) := by grind

-- The frequency ratio numerator and denominator are proportional
-- to 2 + s^2 and 2 + A^2 s^2, respectively.
theorem ratios (x y : R) (hx : 2*x^2 = 1) (hy : 4*y^2 = 5) :
    3*(2+2) = 4*(2+2*x^2) ∧ 6*(2+8) = 5*(2+8*y^2) := by grind

-- The state is (q,p,dq,dp), where d is a derivative in one control.
-- h and f include the axis sign. k and l are integrated differences.
def flow (h f : R) (v : R × R × R × R) : R × R × R × R :=
  let (q,p,dq,dp) := v
  (p,h*q,dp,h*dq+f*q)

def kick (k l : R) (v : R × R × R × R) : R × R × R × R :=
  let (q,_,dq,_) := v
  (0,k*q,0,k*dq+l*q)

-- After integration by parts the two generators cancel from the bound.
theorem smoothDerivative (h f g e k l q p dq dp : R) :
    let v := (q,p,dq,dp)
    let (a,b,c,d) := kick k l (flow h f v)
    let (x,y,z,w) := flow g e (kick k l v)
    (a-x,b-y,c-z,d-w) = (-k*q,k*p,-(k*dq+l*q),k*dp+l*p) := by
  simp [flow, kick]
  grind

end

section
variable {R : Type} [Lean.Grind.CommRing R] [LE R] [LT R]
    [Std.LawfulOrderLT R] [Std.IsLinearOrder R] [Lean.Grind.OrderedRing R]

-- Rounded upper bounds for offset, contraction factor, position error
-- and one Jacobian entry error imply the smooth box inequalities.
theorem smoothMargins (offset lip err deriv floor : R)
    (h0 : 10^6*offset ≤ 1) (h1 : 1000*lip ≤ 29)
    (h2 : 10^7*err ≤ 6144) (h3 : 10^7*deriv ≤ 36864)
    (h4 : 65 ≤ 100*floor) :
    200*offset + lip + 500*err < 1 ∧
    20*(lip + 5*deriv) < 1 ∧ 64 < 100*(floor-err) := by grind

end

#print axioms launch
#print axioms compose
#print axioms ratios
#print axioms smoothDerivative
#print axioms smoothMargins
end Pulse
