import Std

namespace Diffraction

-- Scaled comparison at q=2/3. T bounds nonroot responses in X.
theorem feedback (m x t : Nat) (hx : 7*x ≤ 7*m+2*t) (ht : 3*t ≤ 2*x) :
    17*x ≤ 21*m := by omega

theorem firstPort (m x b : Nat) (hx : 17*x ≤ 21*m) (hb : 3*b ≤ x) :
    17*b ≤ 7*m := by omega

theorem secondPort (m x b : Nat) (hx : 17*x ≤ 21*m) (hb : 9*b ≤ 2*x) :
    51*b ≤ 14*m := by omega

theorem binary (n : Nat) : 2^n * (2^n)^2 = 8^n := by
  rw [← Nat.pow_mul, Nat.mul_comm n 2, Nat.pow_mul, ← Nat.mul_pow]

theorem decay (n : Nat) : 8^(n+1) < 9^(n+1) := by
  induction n with
  | zero => decide
  | succ n ih => rw [Nat.pow_succ 8 (n+1), Nat.pow_succ 9 (n+1)]; omega

variable {R : Type} [Lean.Grind.CommRing R]

theorem signs (a b : R) :
    3*(a+b)^2-2*(a^2+4*a*b+b^2) = (a-b)^2 := by grind

theorem cubic (a b c x y z : R) :
    a*b*c-x*y*z = (a-x)*b*c+x*(b-y)*c+x*y*(c-z) := by grind

theorem detector (a b e : R) :
    (1-e)^2*a-(1+e)^2*b = (1+e^2)*(a-b)-2*e*(a+b) := by grind

theorem remainder (a b x y : R) :
    (a+x)*(b+y)-a*b = a*y+b*x+x*y := by grind

#print axioms feedback
#print axioms firstPort
#print axioms secondPort
#print axioms binary
#print axioms decay
#print axioms signs
#print axioms cubic
#print axioms detector
#print axioms remainder
end Diffraction
