import Std

/- Algebra for the separated-packet limit and the two-receiver budget.
   The analytic inequalities and integer enclosures are separate. -/
namespace EnergyBounds

variable {R : Type} [Lean.Grind.CommRing R]

theorem defect (rho x y z : R) (cone : rho^2 = x^2+y^2+z^2) :
    (rho+z)*(rho-z) = x^2+y^2 := by grind

theorem denominator (q a b c d u v w z : R)
    (h : q = -a^2+b^2+c^2+d^2) :
    -(a+u)^2+(b+v)^2+(c+w)^2+(d+z)^2-q =
    2*(-a*u+b*v+c*w+d*z)-u^2+v^2+w^2+z^2 := by grind

-- Caps on eight signed leaves, four conservation deltas, one pole.
theorem exponents : 24-12-4-1 = 7 ∧ 24-12-4 = 8 ∧ 2*(2+2)+2*3 = 2*7 := by decide

-- The three-pump inequality follows by positivity of the right side.
theorem triple (x y z : R) :
    4*((x+y+z)^3-27*x*y*z) =
    (x+y-2*z)^2*(4*(x+y)+z)+27*z*(x-y)^2 := by grind

theorem split (p a b : R) :
    (p+a+b)^2-8*p*a = (p-a-b)^2+4*p*(b-a) := by grind

-- For a <= b and nonnegative p, the common total p times the
-- smaller private total a is at most (p+a+b)^2 / 8.
theorem smaller (p a b : Nat) (order : a ≤ b) :
    8*p*a ≤ (p+a+b)^2 := by
  have h : 4*p*(a+b) ≤ (p+a+b)^2 := by
    rw [Nat.add_assoc]
    rcases Nat.le_total p (a+b) with h | h
    · obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_le h
      rw [hd]
      exact Nat.le.intro (k := d^2) (by grind)
    · obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_le h
      rw [hd]
      exact Nat.le.intro (k := d^2) (by grind)
  rw [show 8*p*a = 4*p*(a+a) by grind]
  exact Nat.le_trans (Nat.mul_le_mul_left (4*p) (by omega)) h

#print axioms defect
#print axioms denominator
#print axioms exponents
#print axioms triple
#print axioms split
#print axioms smaller

end EnergyBounds
