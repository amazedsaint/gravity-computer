import Std

namespace Crossings

-- The two source pump energies have sum a. The two local sums are b,c.
theorem localPair (a b : Nat) : 4*a*b ≤ (a+b)^2 := by
  rcases Nat.le_total a b with h|h
  · obtain ⟨k,rfl⟩ := Nat.exists_eq_add_of_le h
    have e : (a+(a+k))^2 = 4*a*(a+k)+k^2 := by grind
    omega
  · obtain ⟨k,rfl⟩ := Nat.exists_eq_add_of_le h
    have e : (b+k+b)^2 = 4*(b+k)*b+k^2 := by grind
    omega

theorem split (a b c : Nat) (h : b ≤ c) :
    8*a*b ≤ (a+b+c)^2 := by
  have h₁ : (a+2*b)^2 ≤ (a+b+c)^2 := Nat.pow_le_pow_left (by omega) 2
  have e : 8*a*b = 4*a*(2*b) := by grind
  rw [e]
  exact Nat.le_trans (localPair a (2*b)) h₁

theorem slabs (n : Nat) : 2^(2*n) = (2^n)^2 := by
  rw [Nat.mul_comm, Nat.pow_mul]

theorem speed (mechanical thermal : Nat)
    (a : mechanical ≤ 4960) (b : thermal ≤ 30) :
    mechanical + thermal < 5000 := by omega

theorem gap (a b c : Int) (h : 6757485 ≤ a-b)
    (speed : c-b ≤ 10500) : 6552525 ≤ a-c-2*97230 := by omega

variable {R : Type} [Lean.Grind.CommRing R]

theorem triple (a b c : R) : (a*b)*(a*c)*(b*c)=(a*b*c)^2 := by grind

theorem allocation (a b c : R) :
    (a+b+c)^2-8*a*b=(a-2*b)^2+(c-b)*(2*a+3*b+c) := by grind

theorem balance (a b : R) : (a+b)^2-4*a*b=(a-b)^2 := by grind

theorem dampedStep (h g t : R) : g-(g-h)*t = h*t+(1-t)*g := by grind

#print axioms split
#print axioms localPair
#print axioms slabs
#print axioms speed
#print axioms gap
#print axioms triple
#print axioms allocation
#print axioms balance
#print axioms dampedStep
end Crossings
