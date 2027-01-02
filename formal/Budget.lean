import Std

namespace Budget

-- Scaled nonnegative integer inequalities for the comparison system.
theorem links (m d b f : Nat)
    (hd : 315*d ≤ 315*m+12*b) (hb : 305*b ≤ 6*d+12*f)
    (hf : 305*f ≤ 6*b) : 650183*b ≤ 12810*m := by omega

theorem terminals (m d b f : Nat)
    (hd : 315*d ≤ 315*m+12*b) (hb : 305*b ≤ 6*d+12*f)
    (hf : 305*f ≤ 6*b) : 650183*f ≤ 252*m := by omega

theorem threshold (m b f : Nat) (hm : 0 < m) (hb : 650183*b ≤ 12810*m)
    (hf : 650183*f ≤ 252*m) : 50*b < m ∧ 2500*f < m := by omega

theorem noSeed (d b f : Nat)
    (hd : 315*d ≤ 12*b) (hb : 305*b ≤ 6*d+12*f)
    (hf : 305*f ≤ 6*b) : d=0 ∧ b=0 ∧ f=0 := by omega

theorem crossing : 27*8 + 4^3 < 36*8 := by decide

variable {R : Type} [Lean.Grind.CommRing R]

theorem eliminate (m d b f u v : R) :
    (1-v)*(u*m - (1-v-2*u*u)*b) + 2*u*u*b =
    (1-v)*(u*(m+2*u*b-d)+(u*d+v*b+2*u*f-b)) +
    2*u*(u*b+v*f-f) := by grind

theorem gain (e d : R) : (1+e)*(1+d)-1=e+d+e*d := by grind

theorem sampled (x y a : R) :
    (1-a)^2*x-(1+a)^2*y = (x-y)*(1+a^2)-2*a*(x+y) := by grind

#print axioms links
#print axioms terminals
#print axioms threshold
#print axioms noSeed
#print axioms crossing
#print axioms eliminate
#print axioms gain
#print axioms sampled
end Budget
