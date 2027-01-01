import Std
/- Discrete wiring, radiation accounting and finite parts of the transport
   bounds. The real-variable inequalities and PDE are proved on paper. -/
namespace Interface

def nand (a b : Bool) := !(a && b)
def gatePair (a b c d : Bool) :=
  (nand (nand a b) c, nand (nand a b) d)

theorem fork (a b c d : Bool) :
    gatePair a b c d = ((a && b) || !c, (a && b) || !d) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide +kernel

theorem halfAdder (a b : Bool) :
    let t := nand a b
    (nand (nand a t) (nand b t), nand t t) = (a != b, a && b) := by
  cases a <;> cases b <;> decide +kernel

-- An equal-depth formula, possibly with repeated inputs and constants.
-- The index toggles on every level. Shared gates may be unfolded as a tree.
inductive Clock : Bool → Type where
  | a : Clock false
  | b : Clock false
  | fixed : Bool → Clock false
  | step {p : Bool} : Clock p → Clock p → Clock (!p)

def run {p : Bool} (a b : Bool) : Clock p → Bool
  | .a => a
  | .b => b
  | .fixed c => c
  | .step x y => nand (run a b x) (run a b y)

abbrev ordered (p a b : Bool) : Prop := if p then b ≤ a else a ≤ b

theorem flip :
    ∀ p x x' y y' : Bool, ordered p x x' → ordered p y y' →
    ordered (!p) (nand x y) (nand x' y') := by decide +kernel

theorem layers {p : Bool} (f : Clock p) (a b c d : Bool) (u : a ≤ c) (v : b ≤ d) :
    ordered p (run a b f) (run c d f) := by
  induction f with
  | a => exact u
  | b => exact v
  | fixed x => simp [ordered, run]
  | step l r ih ik => exact flip _ _ _ _ _ ih ik

theorem noXor {p : Bool} (f : Clock p) : ¬ ∀ a b, run a b f = (a != b) := by
  intro h
  have l := layers f false false true false (by decide) (by decide)
  have r := layers f true false true true (by decide) (by decide)
  rw [h, h] at l r
  cases p
  · exact (by decide : ¬ ordered false true false) r
  · exact (by decide : ¬ ordered true false true) l

-- On multiplying all energy by k^d, 2 inputs initially and 2^j
-- partner pulses at each later layer. The closed form excludes k=2.
def budget (k : Nat) : Nat → Nat
  | 0 => 2
  | d+1 => k * budget k d + 2^(d+1)

theorem treeBudget (k d : Nat) :
    k * budget k d + 2^(d+1) = 2 * budget k d + 2*(k-1)*k^d ∨ k=0 := by
  by_cases z : k=0
  · exact Or.inr z
  left
  have h : k = k-1+1 := by omega
  induction d with
  | zero => simp [budget]; omega
  | succ d ih =>
    rw [budget]
    have t := congrArg (fun x : Nat => k*x) ih
    simp only [Nat.pow_succ] at t ⊢
    grind

section
variable {R : Type} [Lean.Grind.CommRing R]

theorem restoreFactor (z : R) :
    3-(4*z^4-z^16)=(z^4-1)^2*(z^8+2*z^4+3) := by grind

theorem rotation (a b x y h : R) (u : a = -h*y) (v : b = h*x) :
    a*x+b*y=0 := by grind

-- e_v - f_u with p,q the differences, (a,b),(c,d) reference waves.
theorem differenceFlux (x y u v a b c d m n t : R) :
    2*(x*(m*u-t*((v+d)*(y+b)-d*b)) + y*(m*v+t*((v+d)*(x+a)-d*a))) -
    2*(u*(n*x-t*((y+b)*(v+d)-b*d)) + v*(n*y+t*((y+b)*(u+c)-b*c))) =
    2*((m-n)*(x*u+y*v) + t*(v*(y*a-x*b)-y*(v*c-u*d))) := by grind

theorem angularBudget (l r h k : R) :
    (l+r+2*(k-1)*h) + (l+r+2*(k-1)*h) = 2*(l+r+(2*k-2)*h) := by grind

theorem firstMoment (f t : R) : (-t)*f + t*f=0 := by grind
end

-- Rational certificates after clearing denominators. The bound on sin(.64)
-- uses x-x^3/6+x^5/120. The bound on cos(.64) uses 1-x²/2+x⁴/24.
theorem trigBounds :
    1000*(120*16*25^4-20*16^3*25^2+16^5)^2 < 357*(120*25^5)^2 ∧
    1000*(24*25^4-12*16^2*25^2+16^4) < 803*(24*25^4) ∧
    2*803^4 < 1000^4 := by decide +kernel

theorem barrierNumbers :
    32*357+640 < 33*1000*11/30 ∧
    160*11*66 + 39*30*32 = 160*30*32 ∧
    39*25>6*160 ∧ 12^2<6*25 ∧ 3*19<2*30 ∧
    48*8*25*33=160*55*3*12 := by decide +kernel

theorem shortfall (length input k : Nat)
    (small : 33*k*length ≤ 160*input) (scale : 32 ≤ k) :
    33*length ≤ 5*input := by
  have lo := Nat.mul_le_mul_right length (Nat.mul_le_mul_left 33 scale)
  omega

#print axioms fork
#print axioms halfAdder
#print axioms flip
#print axioms layers
#print axioms noXor
#print axioms treeBudget
#print axioms restoreFactor
#print axioms rotation
#print axioms differenceFlux
#print axioms angularBudget
#print axioms firstMoment
#print axioms trigBounds
#print axioms barrierNumbers
#print axioms shortfall
end Interface
