import Std

/- Algebra for the reciprocal-amplitude comparison. Polynomial identities hold
   in a commutative ring. Bounds use a linearly ordered field. Rates are
   directional derivatives after substituting the field equations.
   Integrating and checking the cover are separate steps in IndependentBounds.md. -/
namespace Polar

section Algebra
variable {α : Type} [Lean.Grind.CommRing α]

-- Signal x+iy, harmonic p+iq. Use D=|s|², A+iB=conj(s)² b.
def D (x y : α) := x^2+y^2
def A (x y p q : α) := (x^2-y^2)*p + 2*x*y*q
def B (x y p q : α) := (x^2-y^2)*q - 2*x*y*p
def dx (x y p q : α) := x*p+y*q
def dy (x y p q : α) := x*q-y*p
def dp (x y : α) := y^2-x^2
def dq (x y : α) := -2*x*y
def dD (x y p q : α) := 2*x*dx x y p q + 2*y*dy x y p q
def dA (x y p q : α) :=
  (2*x*p+2*y*q)*dx x y p q + (2*x*q-2*y*p)*dy x y p q +
  (x^2-y^2)*dp x y + 2*x*y*dq x y
def dB (x y p q : α) :=
  (2*x*q-2*y*p)*dx x y p q - (2*y*q+2*x*p)*dy x y p q +
  (x^2-y^2)*dq x y - 2*x*y*dp x y

theorem rotatedPower (x y p q : α) :
    A x y p q ^ 2 + B x y p q ^ 2 = D x y ^ 2 * D p q := by
  unfold A B D
  grind

theorem radialRate (x y p q : α) :
    dD x y p q = 2*A x y p q := by
  unfold dD dx dy A
  grind

theorem angularRate (x y p q : α) :
    x*dy x y p q - y*dx x y p q = B x y p q := by
  unfold dx dy B
  grind

theorem realRate (x y p q : α) :
    dA x y p q = 2*D x y*D p q - D x y ^ 2 := by
  unfold dA dx dy dp dq D
  grind

theorem conservedFlux (x y p q : α) :
    dB x y p q = 0 := by
  unfold dB dx dy dp dq
  grind

-- u=A/D, v=B/D. Quotient rule, multiplied through by D².
theorem realQuotient (x y p q : α) :
    dA x y p q*D x y - A x y p q*dD x y p q =
      2*B x y p q ^ 2 - D x y ^ 3 := by
  rw [realRate, radialRate]
  have := rotatedPower x y p q
  grind

theorem imaginaryQuotient (x y p q : α) :
    dB x y p q*D x y - B x y p q*dD x y p q =
      -2*A x y p q*B x y p q := by
  rw [conservedFlux, radialRate]
  grind

-- Q=a/r, Q'=-uQ, v=VQ². Reduce Q''=-u'Q-uQ' without dividing.
theorem reciprocalEquation (Q u v V r E : α)
    (flux : v = V*Q^2) (power : E^2 = r^2+u^2+v^2) :
    -(-r^2+2*v^2)*Q - u*(-u*Q) = E^2*Q - 3*V^2*Q^5 := by
  rw [power, flux]
  grind

theorem recoveredPower (Q u v V r E : α)
    (flux : v = V*Q^2) (power : E^2 = r^2+u^2+v^2) :
    r^2*Q^2 = E^2*Q^2 - (-u*Q)^2 - V^2*Q^6 := by
  rw [power, flux]
  grind

-- At entry h=y/x. Clear x² from the two angular coefficients.
theorem rotateInitial (x y p q h : α) (slope : y = h*x) :
    A x y p q = x^2*(p*(1-h^2)+2*q*h) ∧
    B x y p q = x^2*(q*(1-h^2)-2*p*h) := by
  unfold A B
  rw [slope]
  grind

theorem collectPhase (h p q ratio integral : α) :
    (1+h^2)*h*ratio + ((1-h^2)*q-2*h*p)*integral =
    h*((1+h^2)*ratio - 2*p*integral) + q*integral*(1-h^2) := by
  grind

-- d=(E-U)/(2E)=(a²+V²)/(2E(E+U)).
theorem comparisonWeight (a E U V d : α)
    (power : E^2 = a^2+U^2+V^2) (initial : 2*d*E = E-U) :
    2*d*E*(E+U) = a^2 + V^2 := by
  rw [initial]
  grind

end Algebra

section Bounds
variable {α : Type} [Lean.Grind.Field α] [LE α] [LT α] [Std.LawfulOrderLT α]
  [Std.IsLinearOrder α] [Lean.Grind.OrderedRing α]

-- Chord majorant. diff=Q₀-Q, sum=Q₀+Q, w=z/t and M bounds both Q₀ and Q.
theorem chordGap (diff sum w cap M : α)
    (positive : 0 ≤ diff) (chord : diff ≤ w*cap)
    (bounded : sum ≤ 2*M) (nonneg : 0 ≤ M) :
    diff*sum ≤ 2*M*w*cap := by
  have h := Lean.Grind.OrderedRing.mul_le_mul_of_nonneg_left bounded positive
  have k := Lean.Grind.OrderedRing.mul_le_mul_of_nonneg_left chord (show 0 ≤ 2*M by grind)
  grind

theorem componentSquare (z e : α) (lo : -e ≤ z) (hi : z ≤ e) :
    z^2 ≤ e^2 := by
  have := Lean.Grind.OrderedRing.mul_nonneg (show 0 ≤ e-z by grind) (show 0 ≤ e+z by grind)
  grind

-- x and y are signed errors from the required child.
theorem twoStageError (x y : α)
    (rx : -23/1000 ≤ x ∧ x ≤ 23/1000)
    (iy : -32/10000 ≤ y ∧ y ≤ 32/10000) :
    x^2 + y^2 < (24/1000 : α)^2 := by
  have h := componentSquare x (23/1000) (by grind) rx.2
  have k := componentSquare y (32/10000) (by grind) iy.2
  grind

theorem threeStageError (x y : α)
    (rx : -19/1000 ≤ x ∧ x ≤ 19/1000)
    (iy : -3/1000 ≤ y ∧ y ≤ 3/1000) :
    x^2 + y^2 < (20/1000 : α)^2 := by
  have h := componentSquare x (19/1000) (by grind) rx.2
  have k := componentSquare y (3/1000) (by grind) iy.2
  grind

theorem pulseMargins :
    (20/1000 : α)^2 + 25/12500 < (49/1000 : α)^2 ∧
    (20/1000 : α)^2 + 25/6800 < (64/1000 : α)^2 := by grind

end Bounds

#print axioms rotatedPower
#print axioms radialRate
#print axioms angularRate
#print axioms realRate
#print axioms conservedFlux
#print axioms realQuotient
#print axioms imaginaryQuotient
#print axioms reciprocalEquation
#print axioms recoveredPower
#print axioms rotateInitial
#print axioms collectPhase
#print axioms comparisonWeight
#print axioms chordGap
#print axioms componentSquare
#print axioms twoStageError
#print axioms threeStageError
#print axioms pulseMargins

end Polar
