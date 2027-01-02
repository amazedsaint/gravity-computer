import Std

namespace Action
variable {R : Type} [Lean.Grind.CommRing R]

-- For a squeezed pair with coefficients a,b, amplification of one
-- quadrature is precisely balanced by contraction of its conjugate.
theorem squeeze (a b : R) (h : a^2-b^2=1) : (a+b)*(a-b)=1 := by grind

-- The excess squared gain q^2-1 costs twice q times the conjugate amplitude.
theorem cost (a b q : R) (h : a^2-b^2=1) (w : q=a+b) :
    q^2-1=2*q*b := by grind

-- Denominator 25^2, two slots each retaining 24/25 of the difference.
theorem deficit : 2*(24:Nat)^2 = 25^2+527 ∧ 25^2<2*24^2 := by decide

#print axioms squeeze
#print axioms cost
#print axioms deficit
end Action
