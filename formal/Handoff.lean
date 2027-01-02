import Std

namespace Handoff
variable {R : Type} [Lean.Grind.CommRing R]

-- Spin two under a roll, in real and imaginary parts.
theorem screen (e f c s : R) :
    (c*e+s*f)^2-(c*f-s*e)^2=(c^2-s^2)*(e^2-f^2)+2*c*s*(2*e*f) ∧
    2*(c*e+s*f)*(c*f-s*e)=(c^2-s^2)*(2*e*f)-2*c*s*(e^2-f^2) := by grind

theorem norm (c s : R) (h : c^2+s^2=1) :
    (c^2-s^2)^2+(2*c*s)^2=1 := by
  have q : (c^2-s^2)^2+(2*c*s)^2=(c^2+s^2)^2 := by grind
  rw [q,h]
  grind

-- Two conjugations undo the input sign on phase.
theorem phase (a b p x y : R) :
    b-(a-p+2*x)+2*y=p+(b-a)+2*(y-x) := by grind

-- Shell defect for 2i-k component by component, before summing unit norms.
theorem chord (i k : R) :
    (2*i-k)^2=2*(i-k)^2+2*i^2-k^2 := by grind

-- Count remaining action, excluding the two receivers fed into the children.
theorem ledger (a b c u v : R) :
    (a-u-v)+(b+u)+(c+v)=a+b+c := by grind

-- Calibration errors of both diodes in the differential signal.
theorem contrast (x y u v : R) :
    (1+u)*x-(1+v)*y=(x-y)+u*x-v*y := by grind

#print axioms screen
#print axioms norm
#print axioms phase
#print axioms chord
#print axioms ledger
#print axioms contrast
end Handoff
