import Std

namespace Transfer

variable {R : Type} [Lean.Grind.CommRing R]

-- Project momentum conservation onto the mean probe velocity.
theorem recoil (a b x y : R) :
    2*(a*x-b*y)=(a-b)*(x+y)+(a+b)*(x-y) := by grind

theorem perpendicular (x y a b : R) (h : x*x+y*y=a*a+b*b) :
    (x+a)*(x-a)+(y+b)*(y-b)=0 := by grind

-- The two real interference terms have opposite signs.
theorem exchange (u v z : R) : u*z+v*(-z)=(u-v)*z := by grind

theorem action (z : R) : z+ -z=0 := by grind

theorem fourFrequencies (a b c d : R) : (a*b)*(c*d)=(a*d)*(c*b) := by grind

theorem dark (a b m : Nat) (h : a+b ≤ m) : 2*min a b ≤ m := by omega

-- Orbital inertia equals 4 kg per site times pitch squared times
-- twice the sum of squares from 1 to k, for N = 2k+1.
def squares : Nat → Nat
  | 0 => 0
  | k+1 => squares k+(k+1)^2

theorem orbit (k : Nat) : 6*squares k=k*(k+1)*(2*k+1) := by
  induction k with
  | zero => rfl
  | succ k ih =>
    rw [squares,Nat.mul_add,ih]
    grind

theorem line (n : Nat) (h : 4 ≤ n) : 35 ≤ 8*n+3 := by omega

theorem writes (n w : Nat) : 4792*(53*n*w)=253976*n*w := by grind

theorem total (n : Nat) : 34*(32*n+2)=1088*n+68 := by omega

theorem polarities (q s : Int) (h : s=1 ∨ s= -1) :
    s*(s*q)=q := by rcases h with rfl|rfl <;> grind

#print axioms recoil
#print axioms perpendicular
#print axioms exchange
#print axioms action
#print axioms fourFrequencies
#print axioms dark
#print axioms orbit
#print axioms line
#print axioms writes
#print axioms total
#print axioms polarities

end Transfer
