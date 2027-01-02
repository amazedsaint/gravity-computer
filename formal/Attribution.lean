import Std

namespace Attribution
variable {R : Type} [Lean.Grind.CommRing R]

-- k*q^2 equals the nominal gravitational coefficient.
theorem mimic (k q g : R) (h : k*q^2=g) : -(k*q*(-q))=g ∧ g-k*q*q=0 := by
  constructor <;> grind

-- Two four-slot blocks. The leakage following drive sign is shared.
def slot (a b c t d : R) : R := a+b*t+c*t^2+d

theorem reject (a b a' b' c leak signal : R) :
    slot a b c 0 (leak+signal) - slot a b c 1 (-(leak+signal)) -
    slot a b c 2 (-(leak+signal)) + slot a b c 3 (leak+signal) -
    slot a' b' c 4 (leak-signal) + slot a' b' c 5 (-(leak-signal)) +
    slot a' b' c 6 (-(leak-signal)) - slot a' b' c 7 (leak-signal)
    = 8*signal := by
  unfold slot
  grind

theorem exchange (u v h l : R) :
    h*u+l*v-(l*u+h*v)=(h-l)*(u-v) := by grind

-- The three cleared identities used in the free-arm calculation.
theorem radial (r a d : R) (h : r^2=a^2+d) :
    (r-a)*(r+a)=d := by grind

theorem ray (x y p q v : R) (h : v^2+q=1) :
    (y+v*x)^2+q*(x^2-2*p*x) = x^2+2*(v*y-q*p)*x+y^2 := by
  have := congrArg (fun z => z*x^2) h
  grind

theorem geometric (x : R) :
    (1-x)*(1+x+x^2+x^3+x^4+x^5+x^6)=1-x^7 := by grind

-- Uniform upper and lower comparisons, with all denominators cleared.
theorem seven :
    121*979*10*1000000 < (5000-140)*(16^7-1 : Nat) ∧
    120*978*10*1000 > 5*(16^6-1 : Nat) ∧
    21*121*979*10*1000000 < (50000-21*140)*(16^8-1 : Nat) ∧
    21*120*978*10*1000 > 50*(16^7-1 : Nat) := by decide

#print axioms mimic
#print axioms reject
#print axioms exchange
#print axioms radial
#print axioms ray
#print axioms geometric
#print axioms seven
end Attribution
